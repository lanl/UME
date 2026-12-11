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
  \file test_array_io.cc

  Tests for the binary I/O and comparison of Datastore-resident managed
  Rank-1 arrays (INTA_T and friends). These live with the GPU tests because
  they require an initialized Kokkos.
*/

#include "Ume/DS_Types.hh"
#include "Ume/Datastore.hh"
#include "Ume/SOA_Idx_Mesh.hh"
#include "Ume/array_types.hh"
#include "Ume/mem_exec_spaces.hh"
#include "Ume/utils.hh"
#include <catch2/catch_test_macros.hpp>
#include <sstream>
#include <type_traits>
#include <utility>

using INTA_T = Ume::DS_Types::INTA_T;
using VEC3A_T = Ume::DS_Types::VEC3A_T;
using Ume::Vec3;
using INTV_T = Ume::DS_Types::INTV_T;
using Types = Ume::DS_Types::Types;

namespace {

//! Fill an int array field with i * stride, on the host side
void fill_seq(INTA_T &v, int const n, int const stride = 3) {
  Ume::array_realloc(v, n);
  auto const h = Ume::host_overwrite(v);
  for (int i = 0; i < n; ++i)
    h(i) = i * stride;
}

} // namespace

/* Outside the anonymous namespace: nvcc places limits on the functions an
   extended (device) lambda may be defined in. */
namespace array_io_test {

//! The sum of an int array field's elements, computed by a device kernel
int device_sum(INTA_T const &v) {
  auto const d = Ume::device_read(v);
  int sum = 0;
  Kokkos::parallel_reduce(
      "device_sum", Kokkos::RangePolicy<DevExecSpace>(0, d.extent(0)),
      KOKKOS_LAMBDA(int const i, int &s) { s += d(i); }, sum);
  return sum;
}

//! Add `delta` to every element of an int array field, in a device kernel
void device_add(INTA_T &v, int const delta) {
  auto const d = Ume::device_write(v);
  Kokkos::parallel_for(
      "device_add", Kokkos::RangePolicy<DevExecSpace>(0, d.extent(0)),
      KOKKOS_LAMBDA(int const i) { d(i) += delta; });
}

//! The sum of every component of a Vec3 array field, by a device kernel
double device_component_sum(VEC3A_T const &v) {
  auto const d = Ume::device_read(v);
  double sum = 0.0;
  Kokkos::parallel_reduce(
      "device_component_sum", Kokkos::RangePolicy<DevExecSpace>(0, d.extent(0)),
      KOKKOS_LAMBDA(
          int const i, double &s) { s += d(i)[0] + d(i)[1] + d(i)[2]; },
      sum);
  return sum;
}

//! Scale every element of a Vec3 array field, in a device kernel
void device_scale(VEC3A_T &v, double const factor) {
  auto const d = Ume::device_write(v);
  Kokkos::parallel_for(
      "device_scale", Kokkos::RangePolicy<DevExecSpace>(0, d.extent(0)),
      KOKKOS_LAMBDA(int const i) { d(i) = d(i) * factor; });
}

} // namespace array_io_test

using array_io_test::device_add;
using array_io_test::device_component_sum;
using array_io_test::device_scale;
using array_io_test::device_sum;

TEST_CASE("array round-trip", "[IO][INTA_T]") {
  int const n = 213;
  INTA_T data_out("data_out", 0), data_in("data_in", 0);
  fill_seq(data_out, n);

  std::stringstream iobuf;
  Ume::write_bin(iobuf, data_out);
  Ume::read_bin(iobuf, data_in);

  REQUIRE(data_in.extent(0) == static_cast<size_t>(n));
  REQUIRE(Ume::array_equal(data_out, data_in));
}

TEST_CASE("empty array round-trip", "[IO][INTA_T]") {
  INTA_T data_out("data_out", 0), data_in("data_in", 7);
  std::stringstream iobuf;
  Ume::write_bin(iobuf, data_out);
  Ume::read_bin(iobuf, data_in);
  REQUIRE(data_in.extent(0) == 0);
}

/*! The whole point of matching the std::vector on-disk format is that a field
    can be migrated from INTV to INTA (as m:c>z was) without invalidating
    existing Ume binary files. */
TEST_CASE("array reads a vector-written field", "[IO][INTA_T]") {
  int const n = 97;
  INTV_T vec_out;
  for (int i = 0; i < n; ++i)
    vec_out.emplace_back(i * 3);

  std::stringstream iobuf;
  Ume::write_bin(iobuf, vec_out); // written by the old INTV_T code path
  INTA_T arr_in("arr_in", 0);
  Ume::read_bin(iobuf, arr_in); // read by the new INTA_T code path

  REQUIRE(arr_in.extent(0) == static_cast<size_t>(n));
  auto const h = Ume::host_read(arr_in);
  for (int i = 0; i < n; ++i)
    REQUIRE(h(i) == i * 3);
}

TEST_CASE("vector reads an array-written field", "[IO][INTA_T]") {
  int const n = 97;
  INTA_T arr_out("arr_out", 0);
  fill_seq(arr_out, n);

  std::stringstream iobuf;
  Ume::write_bin(iobuf, arr_out);
  INTV_T vec_in;
  Ume::read_bin(iobuf, vec_in);

  REQUIRE(vec_in.size() == static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    REQUIRE(vec_in[i] == i * 3);
}

/*! Kokkos::View::operator== compares allocation handles, so array_equal has to
    do an element-wise comparison for the mesh operator== to mean anything. */
TEST_CASE("array_equal compares contents, not handles", "[IO][INTA_T]") {
  INTA_T a("a", 0), b("b", 0);
  fill_seq(a, 16);
  fill_seq(b, 16);

  // genuinely distinct allocations
  REQUIRE(a.view_device().data() != b.view_device().data());
  REQUIRE(Ume::array_equal(a, b));
  REQUIRE(Ume::array_equal(a, a));

  // A single differing element must be detected
  Ume::host_write(b)(9) += 1;
  REQUIRE_FALSE(Ume::array_equal(a, b));

  // Differing extents are unequal, not a crash
  INTA_T c("c", 0);
  fill_seq(c, 15);
  REQUIRE_FALSE(Ume::array_equal(a, c));
}

/*! caccess_inta on an INTA entry must hand back the array rather than throwing
    bad_variant_access, and must alias the stored view. */
TEST_CASE("datastore INTA access", "[Datastore][INTA_T]") {
  auto root = Ume::Datastore::create_root();
  root->insert("arr", std::make_unique<Ume::DS_Entry>(Types::INTA));

  auto &w = root->access_inta("arr");
  fill_seq(w, 32);

  auto const &r = root->caccess_inta("arr");
  REQUIRE(r.extent(0) == 32);
  // same allocation, not a copy
  REQUIRE(r.view_device().data() == w.view_device().data());

  auto const h = Ume::host_read(r);
  REQUIRE(h(5) == 15);
}

TEST_CASE("host_read and device_read give read-only views of a field",
    "[INTA_T]") {
  INTA_T v("v", 0);
  fill_seq(v, 5);

  auto const d = Ume::device_read(v);
  STATIC_REQUIRE(
      std::is_const_v<typename std::remove_cvref_t<decltype(d)>::value_type>);
  /* The device side itself, not a copy of it. */
  REQUIRE(d.data() == v.view_device().data());

  auto const h = Ume::host_read(v);
  STATIC_REQUIRE(
      std::is_const_v<typename std::remove_cvref_t<decltype(h)>::value_type>);
  /* The host side, which is the device side's allocation exactly when both
     sides are in the same memory space: in a host-only build and under
     CudaUVMSpace, but not in a discrete device space. */
  REQUIRE((h.data() == v.view_device().data()) ==
      std::is_same_v<INTA_T::t_host::memory_space,
          INTA_T::t_dev::memory_space>);
  for (int i = 0; i < 5; ++i)
    REQUIRE(h(i) == i * 3);

  /* For the std::vector field types, the field itself. */
  INTV_T const vec{1, 2, 3};
  REQUIRE(&Ume::host_read(vec) == &vec);
}

#if defined(KOKKOS_ENABLE_CUDA) && !defined(UME_SERIAL)
TEST_CASE("UME_DISCRETE_DEVICE_MEMORY selects the CUDA memory space",
    "[memory]") {
  /* Kokkos defines KOKKOS_HAS_SHARED_SPACE whenever CUDA is enabled, so a
     build that asked for discrete memory and silently got UVM would pass every
     other test while exercising none of the host/device copies. */
#if defined(UME_DISCRETE_DEVICE_MEMORY)
  STATIC_REQUIRE(std::is_same_v<DefaultMemSpace, Kokkos::CudaSpace>);
#else
  STATIC_REQUIRE(std::is_same_v<DefaultMemSpace, Kokkos::CudaUVMSpace>);
#endif
}
#endif

/* The tests below are what a discrete device memory space
   (UME_DISCRETE_DEVICE_MEMORY) is for. In a host-only build, and under
   CudaUVMSpace, the host and device sides of a field are one allocation, so a
   write that is never marked, or a sync that is never made, still reads back
   correctly; only with two copies does each of them fail without the
   bookkeeping it checks. */

TEST_CASE("a host write reaches a device kernel", "[INTA_T][sync]") {
  INTA_T v("v", 0);
  fill_seq(v, 100); // 0, 3, ..., 297 on the host side
  /* Through a const reference, as kernels get fields from caccess_inta(). */
  REQUIRE(device_sum(std::as_const(v)) == 3 * 4950);
}

TEST_CASE("a device write reaches the host", "[INTA_T][sync]") {
  INTA_T v("v", 0);
  fill_seq(v, 10);
  device_add(v, 1);
  auto const h = Ume::host_read(std::as_const(v));
  for (int i = 0; i < 10; ++i)
    REQUIRE(h(i) == 3 * i + 1);
}

TEST_CASE("a host write keeps what a device kernel wrote", "[INTA_T][sync]") {
  INTA_T v("v", 0);
  fill_seq(v, 10); // sum 135
  device_add(v, 1); // sum 145, on the device side only
  /* host_write() has to bring the host side up to date before marking it:
     marking it alone would make the device side's +1s the stale copy. */
  Ume::host_write(v)(0) = 1000; // was 1
  REQUIRE(device_sum(v) == 145 - 1 + 1000);
}

TEST_CASE(
    "array_realloc to the same extent zeroes both sides", "[INTA_T][sync]") {
  INTA_T v("v", 0);
  fill_seq(v, 8);
  REQUIRE(device_sum(v) == 84); // both sides now hold 0, 3, ..., 21
  /* Kokkos::realloc() to the same extent zeroes the device side only and
     marks both current, leaving the host side's old contents as though they
     were synced. */
  Ume::array_realloc(v, 8);
  auto const h = Ume::host_read(std::as_const(v));
  for (int i = 0; i < 8; ++i)
    REQUIRE(h(i) == 0);
  REQUIRE(device_sum(v) == 0);
}

TEST_CASE("array_realloc zeroes a Vec3 array field", "[VEC3A_T][sync]") {
  /* Vec3's default constructor leaves its components uninitialized, so
     Kokkos's own initialization of a new allocation, and its fill with
     value_type{} on a realloc to the same extent, would leave garbage. */
  VEC3A_T v("v", 0);
  for (int const n : {4, 4, 6}) { // grow from empty, keep, grow
    {
      auto const h = Ume::host_overwrite(v);
      for (std::size_t i = 0; i < h.extent(0); ++i)
        h(i) = Vec3(7.0);
    }
    Ume::array_realloc(v, n);
    REQUIRE(device_component_sum(v) == 0.0);
    auto const h = Ume::host_read(std::as_const(v));
    for (int i = 0; i < n; ++i)
      REQUIRE(h(i) == Vec3(0.0));
  }
}

TEST_CASE("array_realloc_host zeroes the host side and leaves the device "
          "side stale",
    "[INTA_T][VEC3A_T][sync]") {
  constexpr bool separate = !INTA_T::impl_dualview_is_single_device;
  INTA_T v("v", 0);
  SECTION("grow from empty") {
    auto const h = Ume::array_realloc_host(v, 6);
    REQUIRE(v.extent(0) == 6);
    for (int i = 0; i < 6; ++i)
      REQUIRE(h(i) == 0);
  }
  SECTION("the same extent, after a device write") {
    fill_seq(v, 6);
    device_add(v, 5); // the device side is newest
    auto const h = Ume::array_realloc_host(v, 6);
    for (int i = 0; i < 6; ++i)
      REQUIRE(h(i) == 0);
  }
  /* The device side was not written, only marked stale, and a kernel sees
     the zeros once it asks. */
  if constexpr (separate)
    CHECK(v.need_sync_device());
  REQUIRE(device_sum(v) == 0);

  VEC3A_T w("w", 0);
  {
    auto const h = Ume::array_realloc_host(w, 3); // Vec3 zeroes explicitly
    for (int i = 0; i < 3; ++i)
      REQUIRE(h(i) == Vec3(0.0));
  }
  REQUIRE(device_component_sum(w) == 0.0);
}

TEST_CASE("a field read from a stream reaches a device kernel",
    "[INTA_T][sync][IO]") {
  /* A Datastore entry starts as a default-constructed DualView, which has no
     record of which side is current until it is first sized; read_bin() is
     what sizes the corner maps when a mesh is read. */
  INTV_T const values{4, 8, 15, 16, 23, 42};
  std::stringstream iobuf;
  Ume::write_bin(iobuf, values);

  auto root = Ume::Datastore::create_root();
  root->insert("arr", std::make_unique<Ume::DS_Entry>(Types::INTA));
  Ume::read_bin(iobuf, root->access_inta("arr"));
  REQUIRE(device_sum(root->caccess_inta("arr")) == 108);
}

TEST_CASE(
    "a Vec3 array field goes from host to device and back", "[VEC3A_T][sync]") {
  /* Vec3 is the first value type in a DualView that is not a scalar: its
     subscripts and arithmetic run in the kernels as well as on the host. */
  VEC3A_T v("v", 0);
  Ume::array_realloc(v, 4);
  {
    auto const h = Ume::host_overwrite(v);
    for (int i = 0; i < 4; ++i) {
      double const x = static_cast<double>(i);
      h(i) = Vec3({x, 2.0 * x, 3.0 * x});
    }
  }
  REQUIRE(device_component_sum(std::as_const(v)) == 36.0); // 6 * (0+1+2+3)

  device_scale(v, 2.0);
  auto const h = Ume::host_read(std::as_const(v));
  for (int i = 0; i < 4; ++i) {
    double const x = static_cast<double>(i);
    REQUIRE(h(i)[0] == 2.0 * x);
    REQUIRE(h(i)[1] == 4.0 * x);
    REQUIRE(h(i)[2] == 6.0 * x);
  }
}

/*! array_resize must preserve the overlapping elements: scale_mesh grows a
    populated connectivity map and then derives the new half from the old. */
TEST_CASE("array_resize preserves contents", "[INTA_T]") {
  INTA_T v("v", 0);

  SECTION("grow from empty") {
    Ume::array_resize(v, 8);
    REQUIRE(v.extent(0) == 8);
  }

  SECTION("grow a populated array") {
    fill_seq(v, 8);
    Ume::array_resize(v, 16);
    REQUIRE(v.extent(0) == 16);
    auto const h = Ume::host_read(v);
    for (int i = 0; i < 8; ++i)
      REQUIRE(h(i) == i * 3); // original half survived
  }

  SECTION("shrink a populated array") {
    fill_seq(v, 8);
    Ume::array_resize(v, 4);
    REQUIRE(v.extent(0) == 4);
    auto const h = Ume::host_read(v);
    for (int i = 0; i < 4; ++i)
      REQUIRE(h(i) == i * 3);
  }

  SECTION("shrink to empty") {
    fill_seq(v, 8);
    Ume::array_resize(v, 0);
    REQUIRE(v.extent(0) == 0);
  }

  SECTION("resize to the same extent") {
    fill_seq(v, 8);
    Ume::array_resize(v, 8);
    REQUIRE(v.extent(0) == 8);
    auto const h = Ume::host_read(v);
    REQUIRE(h(7) == 21);
  }
}

/*! End-to-end check of the corner map migration: Corners::resize/write/read
    and operator== must all work now that m:c>z and m:c>p are INTA_T. This is
    the path txt2bin's write/read verification exercises. */
TEST_CASE("corners round-trip with INTA corner maps", "[Mesh][INTA_T]") {
  int const local = 24, total = 32, ghost = 8;

  Ume::SOA_Idx::Mesh out;
  out.corners.resize(local, total, ghost);

  /* Both maps are array fields; fill them on the host side. */
  auto &c2z = out.corners.ds().access_inta("m:c>z");
  auto &c2p = out.corners.ds().access_inta("m:c>p");
  REQUIRE(c2z.extent(0) == static_cast<size_t>(total));
  REQUIRE(c2p.extent(0) == static_cast<size_t>(total));
  {
    auto const hz = Ume::host_overwrite(c2z);
    auto const hp = Ume::host_overwrite(c2p);
    for (int c = 0; c < total; ++c) {
      hz(c) = (c * 7) % 11;
      hp(c) = (c * 5) % 13;
    }
  }

  for (int c = 0; c < total; ++c) {
    out.corners.mask[c] = static_cast<short>(c % 3);
    out.corners.comm_type[c] = c % 4;
  }

  std::stringstream iobuf;
  out.corners.write(iobuf);

  Ume::SOA_Idx::Mesh in;
  in.corners.read(iobuf);

  REQUIRE(in.corners.size() == total);
  for (char const *map : {"m:c>z", "m:c>p"}) {
    REQUIRE(in.corners.ds().caccess_inta(map).extent(0) ==
        static_cast<size_t>(total));
    REQUIRE(Ume::array_equal(out.corners.ds().caccess_inta(map),
        in.corners.ds().caccess_inta(map)));
  }
  REQUIRE(out.corners == in.corners);

  /* A difference in either map alone must make the corners compare unequal --
     otherwise txt2bin's verification would silently pass on corrupt data. */
  for (char const *map : {"m:c>z", "m:c>p"}) {
    auto &in_map = in.corners.ds().access_inta(map);
    Ume::host_write(in_map)(total / 2) += 1;

    REQUIRE_FALSE(out.corners == in.corners);

    /* Restore, so the next iteration tests its map in isolation. */
    Ume::host_write(in_map)(total / 2) -= 1;
    REQUIRE(out.corners == in.corners);
  }
}
