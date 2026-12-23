/*
  Copyright (c) 2023, Triad National Security, LLC. All rights reserved.

  This is open source software; you can redistribute it and/or modify it under
  the terms of the BSD-3 License. If software is modified to produce derivative
  works, such modified software should be clearly marked, so as not to confuse
  it with the version available from LANL. Full text of the BSD-3 License can be
  found in the LICENSE.md file, and the full assertion of copyright in the
  NOTICE.md file.
*/

/*!
  \file test_comm_buffers.cc

  Tests for the pack/unpack layer that every gather and scatter runs through.
*/

#include "Ume/Comm_Buffers.hh"
#ifdef HAVE_MPI
#include "Ume/Comm_MPI.hh"
#endif
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cstddef>
#include <utility>
#include <vector>

using namespace Ume;
using namespace Ume::Comm;

namespace {

//! Two remotes, so that the second one's offset into the buffer matters
Neighbors two_remotes() { return Neighbors{{1, {0, 2, 4}}, {3, {1, 5}}}; }

} // namespace

/* Outside the anonymous namespace: nvcc places limits on the functions an
   extended (device) lambda may be defined in. */
namespace comm_buffers_test {

//! The sum of a double array field's elements, computed by a device kernel
double device_sum(DS_Types::DBLA_T const &field) {
  auto const d = Ume::device_read(field);
  double sum = 0.0;
  Kokkos::parallel_reduce(
      "device_sum", Kokkos::RangePolicy<DevExecSpace>(0, d.extent(0)),
      KOKKOS_LAMBDA(int const i, double &s) { s += d(i); }, sum);
  return sum;
}

} // namespace comm_buffers_test

TEMPLATE_TEST_CASE("comm buffers: pack then unpack is the identity", "[comm]",
    DS_Types::INTV_T, DS_Types::DBLV_T, DS_Types::VEC3V_T) {
  using Field = TestType;
  using Elem = typename Field::value_type;

  Field field(8);
  for (std::size_t i = 0; i < field.size(); ++i)
    field[i] =
        Elem(static_cast<typename DS_Type_Info<Field>::base_type>(i + 1));
  Field const original = field;

  Buffers<Field> bufs{two_remotes()};
  REQUIRE(bufs.num_entries() == 5);
  bufs.pack(field);

  /* Scribble over the field so the unpack has to put the values back rather
     than merely leave them alone. */
  for (auto &e : field)
    e = Elem(0);
  // Positive control: the scribble must flip the comparison checked below.
  for (std::size_t i : {0u, 2u, 4u, 1u, 5u})
    REQUIRE_FALSE(field[i] == original[i]);
  bufs.unpack(field, Op::OVERWRITE);

  for (std::size_t i : {0u, 2u, 4u, 1u, 5u})
    CHECK(field[i] == original[i]);
}

/*! The same round-trip for a view-backed field. This is a separate case rather
    than another type in the template above, because that body relies on
    std::vector semantics that a Kokkos view does not share: `Field const
    original = field` would copy the allocation handle rather than the
    contents, so every comparison against `original` would read the scribbled
    field and pass no matter what pack/unpack did. */
TEST_CASE("comm buffers: pack then unpack is the identity for an array field",
    "[comm][DBLA_T]") {
  using Field = DS_Types::DBLA_T;
  constexpr bool tracks_newest = !Field::impl_dualview_is_single_device;
  Field field("field", 8);
  Field scribbled("scribbled", 8);
  Field original("original", 8);
  for (Field *f : {&field, &scribbled, &original}) {
    auto const h = Ume::host_overwrite(*f);
    for (std::size_t i = 0; i < h.extent(0); ++i)
      h(i) = static_cast<double>(i + 1);
  }
  REQUIRE(Ume::array_equal(field, original));

  Buffers<Field> bufs{two_remotes()};
  REQUIRE(bufs.num_entries() == 5);
  bufs.pack(field);

  /* Scribble over the field so the unpack has to put the values back rather
     than merely leave them alone. On the device side, leaving the host side
     stale: the control reads `scribbled`, as reading `field` would sync it. */
  for (Field *f : {&field, &scribbled})
    Kokkos::deep_copy(Ume::device_overwrite(*f), 0.0);
  REQUIRE_FALSE(Ume::array_equal(scribbled, original));
  if constexpr (tracks_newest)
    REQUIRE(field.need_sync_host());

  bufs.unpack(field, Op::OVERWRITE);
  if constexpr (tracks_newest)
    CHECK(field.need_sync_host()); // unpacked on the device side

  /* Only the exchanged entities come back; the rest stay zero. */
  auto const h_field = Ume::host_read(field);
  auto const h_original = Ume::host_read(original);
  for (std::size_t i : {0u, 2u, 4u, 1u, 5u})
    CHECK(h_field(i) == h_original(i));
  for (std::size_t i : {3u, 6u, 7u})
    CHECK(h_field(i) == 0.0);

  /* And a kernel sees what the unpack wrote. */
  CHECK(comm_buffers_test::device_sum(field) == 1.0 + 3.0 + 5.0 + 2.0 + 6.0);
}

namespace {

/*! An array field of `n` elements, element i built from the base value
    `value(i)`, written on the host side. */
template <class Field, class Value>
Field filled(std::size_t const n, Value const value) {
  using Elem = typename Field::non_const_value_type;
  using Base = typename DS_Type_Info<Field>::base_type;
  Field field("field", n);
  auto const h = Ume::host_overwrite(field);
  for (std::size_t i = 0; i < n; ++i)
    h(i) = Elem(static_cast<Base>(value(i)));
  return field;
}

/* Remotes that share entities: 2 is sent by all three and 4 by two, so an
   unpack has to combine them, in remote order. */
Neighbors overlapping_remotes() {
  return Neighbors{{1, {0, 2, 4}}, {3, {2, 5}}, {5, {4, 2, 7}}};
}

} // namespace

TEMPLATE_TEST_CASE("comm buffers: device and host packing fill the same "
                   "buffer",
    "[comm][sync]", DS_Types::DBLA_T, DS_Types::VEC3A_T) {
  using Field = TestType;
  Field const field =
      filled<Field>(8, [](std::size_t i) { return 1.5 * (i + 1); });
  Buffers<Field> on_host{overlapping_remotes()};
  Buffers<Field> on_device{overlapping_remotes()};
  on_host.pack_host(field);
  on_device.pack_device(field);
  REQUIRE(on_host.buf == on_device.buf);
}

TEMPLATE_TEST_CASE("comm buffers: device and host unpacking agree for every "
                   "op",
    "[comm][sync]", DS_Types::DBLA_T, DS_Types::VEC3A_T) {
  using Field = TestType;
  using Base = typename DS_Type_Info<Field>::base_type;
  auto const original = [](std::size_t i) { return 2.0 * (i + 1); };
  Buffers<Field> bufs{overlapping_remotes()};
  /* Buffer values on both sides of the field's, so that MAX and MIN keep
     some of each, and that are not exact in binary, so that SUM's order of
     combination shows in the last bit. */
  for (std::size_t j = 0; j < bufs.buf.size(); ++j)
    bufs.buf[j] = static_cast<Base>(0.1 * (j % 2 == 0 ? 37 + j : 3 + j));

  for (Op const op : {Op::OVERWRITE, Op::MAX, Op::MIN, Op::SUM}) {
    CAPTURE(static_cast<int>(op));
    Field on_host = filled<Field>(8, original);
    Field on_device = filled<Field>(8, original);
    bufs.unpack_host(on_host, op);
    bufs.unpack_device(on_device, op);
    REQUIRE(Ume::array_equal(on_host, on_device));
    REQUIRE_FALSE(Ume::array_equal(on_host, filled<Field>(8, original)));
  }
}

TEMPLATE_TEST_CASE("comm buffers: pack and unpack run where the field is "
                   "newest",
    "[comm][sync]", DS_Types::DBLA_T, DS_Types::VEC3A_T) {
  using Field = TestType;
  if constexpr (Field::impl_dualview_is_single_device) {
    SKIP("a single-device DualView records no newest side");
  } else {
    Buffers<Field> bufs{overlapping_remotes()};
    Field field = filled<Field>(8, [](std::size_t i) { return 1.0 + i; });

    /* Device side newest: neither call may bring the host side up to date. */
    (void)Ume::device_write(field);
    bufs.pack(field);
    CHECK(field.need_sync_host());
    bufs.unpack(field, Op::SUM);
    CHECK(field.need_sync_host());

    /* Host side newest: pack and unpack stay on the host. */
    (void)Ume::host_write(field);
    bufs.pack(field);
    bufs.unpack(field, Op::SUM);
    CHECK(field.need_sync_device());
  }
}

TEST_CASE("neighbors: only a repeat under one remote fails "
          "elements_unique_per_remote",
    "[comm]") {
  CHECK(elements_unique_per_remote(Neighbors{}));
  CHECK(elements_unique_per_remote(overlapping_remotes()));
  CHECK_FALSE(
      elements_unique_per_remote(Neighbors{{1, {0, 2}}, {3, {5, 1, 5}}}));
}

TEMPLATE_TEST_CASE("comm buffers: unpack stays on the host when a remote "
                   "lists an element twice",
    "[comm][sync]", DS_Types::DBLA_T, DS_Types::VEC3A_T) {
  using Field = TestType;
  Neighbors const repeated{{1, {0, 2, 2}}, {3, {1, 5}}};
  auto const value = [](std::size_t i) { return 1.0 + i; };
  Field field = filled<Field>(8, value);
  Field const sent = filled<Field>(8, value);
  Buffers<Field> bufs{repeated, nullptr, elements_unique_per_remote(repeated)};

  (void)Ume::device_write(field); // the device side is the newest
  bufs.pack(field);
  bufs.unpack(field, Op::SUM);
  if (!Field::impl_dualview_is_single_device)
    CHECK(field.need_sync_device());

  auto const h = Ume::host_read(field);
  auto const s = Ume::host_read(sent);
  CHECK(h(2) == s(2) + s(2) + s(2));
  CHECK(h(0) == s(0) + s(0));
  CHECK(h(3) == s(3));
}

TEST_CASE("comm buffers: a cached device map is uploaded once and follows "
          "invalidate",
    "[comm][sync]") {
  using Field = DS_Types::DBLA_T;
  Field const field = filled<Field>(8, [](std::size_t i) { return 1.0 + i; });
  Neighbors const a{{1, {0, 2, 4}}, {3, {1, 5}}};
  Neighbors const b{{1, {7, 6, 5}}, {3, {4, 3}}}; // the same lengths
  Ume::DeviceMirror<size_t> cache;

  Buffers<Field> first{a, &cache};
  first.pack_device(field);
  Buffers<Field> reference_a{a};
  reference_a.pack_host(field);
  REQUIRE(first.buf == reference_a.buf);
  auto const uploaded = cache.view(first.b2e_m);

  /* Another exchange over the same neighbors reuses the upload. */
  Buffers<Field> again{a, &cache};
  again.pack_device(field);
  REQUIRE(again.buf == reference_a.buf);
  REQUIRE(cache.view(again.b2e_m).data() == uploaded.data());

  /* New neighbor lists of the same lengths, announced by invalidate(). */
  cache.invalidate();
  Buffers<Field> second{b, &cache};
  second.pack_device(field);
  Buffers<Field> reference_b{b};
  reference_b.pack_host(field);
  REQUIRE(second.buf == reference_b.buf);
}

TEST_CASE(
    "comm buffers: every component of a Vec3 gets its own slot", "[comm]") {
  /* `pack` has to advance the buffer cursor by the whole element.  When it did
     not, every Vec3 landed on top of the first one, so a buffer holding N
     points held one point's coordinates and N-1 zeros -- which is invisible
     until two entities are exchanged with the same remote. */
  DS_Types::VEC3V_T field(8, Vec3(0.0));
  field[0] = Vec3({1.0, 2.0, 3.0});
  field[2] = Vec3({4.0, 5.0, 6.0});
  field[4] = Vec3({7.0, 8.0, 9.0});

  Buffers<DS_Types::VEC3V_T> bufs{Neighbors{{1, {0, 2, 4}}}};
  bufs.pack(field);

  double const *const buf = bufs.get_buf();
  std::vector<double> const packed(buf, buf + 9);
  CHECK(packed == std::vector<double>{1, 2, 3, 4, 5, 6, 7, 8, 9});
}

#ifdef HAVE_MPI
namespace {

/*! A field of 8 elements, numbered 1..8, and a zeroed one of the same size.
    The array field types need a label and are filled through their host
    side, so they cannot share the std::vector spelling. */
template <class Field> std::pair<Field, Field> numbered_and_zeroed() {
  using Elem = typename Field::value_type;
  using Base = typename DS_Type_Info<Field>::base_type;
  constexpr std::size_t n = 8;

  if constexpr (Ume::Rank1DualView<Field>) {
    Field field("field", n);
    auto const h = Ume::host_overwrite(field);
    for (std::size_t i = 0; i < n; ++i)
      h(i) = Elem(static_cast<Base>(i + 1));
    Field received("received", 0);
    Ume::array_realloc(received, n);
    return {field, received};
  } else {
    Field field(n);
    for (std::size_t i = 0; i < n; ++i)
      field[i] = Elem(static_cast<Base>(i + 1));
    return {field, Field(n, Elem(0))};
  }
}

//! Read element `e` of a field of any Datastore type, on the host
template <class Field>
auto element(Field const &field, int const e) -> typename Field::value_type {
  if constexpr (Ume::Rank1DualView<Field>)
    return Ume::host_read(field)(e);
  else
    return field[e];
}

//! Exchange `neighs` with this rank and check the receives match the sends
template <class Field>
void check_exchange_with_self(Comm::MPI &comm, Neighbors const &neighs) {
  auto [field, received] = numbered_and_zeroed<Field>();

  Buffers<Field> sends{neighs};
  Buffers<Field> recvs{neighs};
  sends.pack(field);
  comm.exchange(sends, recvs);

  for (auto const &n : neighs)
    for (int const e : n.elements)
      // Positive control: only the unpack can make these equal.
      CHECK_FALSE(element(received, e) == element(field, e));
  recvs.unpack(received, Op::OVERWRITE);
  for (auto const &n : neighs)
    for (int const e : n.elements)
      CHECK(element(received, e) == element(field, e));
}

} // namespace

/* MPI_Init can run only once per process, so this is one test case rather
   than a template test case or sections, which would construct `comm` again.
   It runs on any number of ranks: every remote is the calling rank itself. */
TEST_CASE("comm MPI: exchange with empty remotes and map virtual ranks",
    "[comm][mpi]") {
  Comm::MPI comm(nullptr, nullptr);
  int const me = comm.pe();
  // Entity::gather, scatter and gathscat skip a transport that does not.
  CHECK(comm.does_exchanges());

  /* An empty remote at the end of the list has buf_offset == buf.size(), and
     one alone has an empty buffer: in both, the remote's start address has to
     be taken without indexing the buffer. */
  for (Neighbors const &neighs :
      {Neighbors{{me, {1, 3}}, {me, {}}}, Neighbors{{me, {}}}}) {
    check_exchange_with_self<DS_Types::INTV_T>(comm, neighs);
    check_exchange_with_self<DS_Types::DBLV_T>(comm, neighs);
    check_exchange_with_self<DS_Types::DBLA_T>(comm, neighs);
    check_exchange_with_self<DS_Types::VEC3V_T>(comm, neighs);
    check_exchange_with_self<DS_Types::VEC3A_T>(comm, neighs);
  }

  /* Every rank contributes one int to the virtual-to-real map.  On one rank
     any count fits; it takes two or more to see a count of numpe per rank
     overflow the gathered array. */
  constexpr int shift = 100;
  // Positive control: without the map, a virtual PE is taken as a real one.
  CHECK(comm.translate_pe(me + shift) == me + shift);
  comm.set_virtual_rank(me + shift);
  for (int r = 0; r < comm.numpe(); ++r)
    CHECK(comm.translate_pe(r + shift) == r);

  comm.stop();
}
#endif
