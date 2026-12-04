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
  \file test_loopback.cc

  Does a decomposition still compute the same physics?  `test_partition.cc`
  checks that a partition is well formed; this checks that its gradient
  matches the serial mesh's.  A `Comm::Loopback::Group` runs every rank in
  this process, so unlike `partition_mpi_compare` it needs no `USE_MPI=ON`.

  The tolerance is relative and not zero: a partition reorders the
  accumulation in `gradzatz`, so the answers agree only to roundoff.
*/

#include "Ume/Brick_Mesh.hh"
#include "Ume/Comm_Loopback.hh"
#include "Ume/Decompose.hh"
#include "Ume/Partition.hh"
#include "Ume/SOA_Idx_Mesh.hh"
#include "Ume/gradient.hh"
#include "Ume/mesh_audit.hh"
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <cmath>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using namespace Ume;
using Ume::SOA_Idx::Mesh;
using Group = Ume::Comm::Loopback::Group;
using DBLV_T = Ume::DS_Types::DBLV_T;
using INTV_T = Ume::DS_Types::INTV_T;
using VEC3V_T = Ume::DS_Types::VEC3V_T;
using VEC3_T = Ume::DS_Types::VEC3_T;

namespace {

Brick::Spec mixed_spec() {
  Brick::Spec spec;
  spec.nx = 4;
  spec.ny = 3;
  spec.nz = 2;
  spec.tet_fraction = 0.5;
  return spec;
}

//! The real zones of `mesh`, in local index order
std::vector<int> real_zones(Mesh const &mesh) {
  std::vector<int> v;
  for (int z = 0; z < mesh.zones.local_size(); ++z)
    if (mesh.zones.mask[static_cast<std::size_t>(z)] >= 1)
      v.push_back(z);
  return v;
}

//! One decomposition of one brick, with every rank extracted and ready to run
/*! The ranks are held by pointer because a `Mesh` is pinned to its
    construction address.  Each has a `Loopback` Transport attached, so its
    derived variables may be touched only inside `group.run`. */
struct Ranks {
  Mesh serial;
  Part::Decomposition d;
  Group group;
  std::vector<std::unique_ptr<Mesh>> parts;

  Ranks(Brick::Spec const &spec, std::string_view method, int const nparts)
      : d{split(spec, method, nparts)}, group{nparts} {
    for (int r = 0; r < nparts; ++r) {
      parts.push_back(std::make_unique<Mesh>());
      parts.back()->comm = &group[r];
      Part::extract(serial, d, r, *parts.back());
    }
  }

  int nparts() const { return d.nparts; }
  Mesh &operator[](int const r) { return *parts[static_cast<std::size_t>(r)]; }

private:
  //! Build the brick into `serial` and decompose it
  Part::Decomposition split(
      Brick::Spec const &spec, std::string_view method, int const nparts) {
    Ume::attach_serial_transport(serial);
    Brick::build(spec, serial);
    Part::Options opt;
    opt.nparts = nparts;
    Part::Zone_Map z2r;
    Part::make(method)->assign(serial, opt, z2r);
    return Part::build_decomposition(serial, std::move(z2r), nparts);
  }
};

//! The zone-centered gradient of a field that is `spike` in one zone alone
/*! `spiked` is a local zone index, or -1 on a rank that does not hold the
    zone being perturbed -- which still has to take the gradient, because its
    corners contribute to points that the spiked zone's rank owns. */
VEC3V_T gradient_of_a_spike(Mesh &mesh, int const spiked) {
  DBLV_T zfield(static_cast<std::size_t>(mesh.zones.size()), 0.0);
  if (spiked >= 0)
    zfield[static_cast<std::size_t>(spiked)] = 100000.0;
  VEC3V_T zgrad, pgrad;
  Ume::gradzatz(mesh, zfield, zgrad, pgrad);
  return zgrad;
}

} // namespace

/* --------------------------- the transport alone -------------------------- */

TEST_CASE("loopback: a rank cannot communicate outside a run", "[loopback]") {
  Group group(2);
  Ume::Comm::Neighbors none;
  Ume::Comm::Buffers<INTV_T> sends(none), recvs(none);

  /* Outside `run` there is no other rank to wait for, so this throws rather
     than deadlocks. */
  CHECK_THROWS_AS(group[0].exchange(sends, recvs), std::logic_error);
}

TEST_CASE("loopback: a group of one has nobody to talk to", "[loopback]") {
  Group group(1);
  CHECK(group.nranks() == 1);
  CHECK(group[0].id() == 0);
  CHECK_THROWS_AS(group[1], std::out_of_range);
  CHECK_THROWS_AS(Group(0), std::invalid_argument);

  int visited = -1;
  group.run([&](int const r) { visited = r; });
  CHECK(visited == 0);
}

TEST_CASE(
    "loopback: a gathered sum reaches every copy of a point", "[loopback]") {
  /* The pattern of `ume_mpi`'s `test_point_gathscat`: a copy holds -1 and a
     source holds its number of copies, so a SUM leaves every shared point at
     zero and every private one at the background value.  `linear` because it
     cuts far more faces than a slab does. */
  Ranks ranks(mixed_spec(), "linear", 4);
  int const background = 100;

  std::vector<INTV_T> field(static_cast<std::size_t>(ranks.nparts()));
  ranks.group.run([&](int const r) {
    Mesh &mesh = ranks[r];
    INTV_T &f = field[static_cast<std::size_t>(r)];
    f.assign(static_cast<std::size_t>(mesh.points.size()), background);
    for (auto const &n : mesh.points.myCpys)
      for (int const e : n.elements)
        f[static_cast<std::size_t>(e)] = -1;
    std::map<int, int> copies;
    for (auto const &n : mesh.points.mySrcs)
      for (int const e : n.elements)
        copies[e] += 1;
    for (auto const &[e, count] : copies)
      f[static_cast<std::size_t>(e)] = count;

    mesh.points.gathscat(Ume::Comm::Op::SUM, f);
  });

  int shared = 0;
  for (int r = 0; r < ranks.nparts(); ++r) {
    INFO("rank " << r);
    Mesh const &mesh = ranks[r];
    INTV_T const &f = field[static_cast<std::size_t>(r)];
    for (int p = 0; p < mesh.points.local_size(); ++p) {
      auto const type = mesh.points.comm_type[static_cast<std::size_t>(p)];
      int const got = f[static_cast<std::size_t>(p)];
      if (type == Ume::SOA_Idx::Entity::INTERNAL) {
        CHECK(got == background);
      } else {
        CHECK(got == 0);
        shared += 1;
      }
    }
  }
  /* If the decomposition had no shared points at all the checks above would
     pass without having looked at the transport. */
  CHECK(shared > 0);
}

/* ------------------------- the numerical equivalence ---------------------- */

TEST_CASE(
    "loopback: a partitioned gradient is the serial gradient", "[loopback]") {
  /* Part counts that do and do not divide the 24-zone brick. */
  for (std::string const &method : Part::methods()) {
    for (int const nparts : {1, 2, 3, 5}) {
      INFO(method << " nparts=" << nparts);
      Ranks ranks(mixed_spec(), method, nparts);

      /* The perturbed zone is chosen in serial index space; each rank finds
         its local copy through the layout. */
      std::vector<int> const interior = real_zones(ranks.serial);
      REQUIRE(!interior.empty());
      int const spiked = interior[interior.size() / 2];
      VEC3V_T const want = gradient_of_a_spike(ranks.serial, spiked);

      double scale = 0.0;
      for (int const z : interior)
        scale = std::max(scale, vectormag(want[static_cast<std::size_t>(z)]));
      REQUIRE(scale > 0.0);

      std::vector<VEC3V_T> got(static_cast<std::size_t>(nparts));
      ranks.group.run([&](int const r) {
        Mesh &mesh = ranks[r];
        int local = -1;
        for (int z = 0; z < mesh.zones.local_size(); ++z)
          if (ranks.d.zones.global_index(r, z) == spiked &&
              mesh.zones.mask[static_cast<std::size_t>(z)] >= 1) {
            local = z;
            break;
          }
        got[static_cast<std::size_t>(r)] = gradient_of_a_spike(mesh, local);
      });

      /* That the ranks cover every serial zone is `check_partitions`'s job,
         not re-checked here. */
      double worst = 0.0;
      int compared = 0;
      for (int r = 0; r < nparts; ++r) {
        Mesh const &mesh = ranks[r];
        VEC3V_T const &mine = got[static_cast<std::size_t>(r)];
        for (int const z : real_zones(mesh)) {
          int const g = ranks.d.zones.global_index(r, z);
          worst = std::max(worst,
              vectormag(mine[static_cast<std::size_t>(z)] -
                  want[static_cast<std::size_t>(g)]));
          compared += 1;
        }
      }
      CHECK(compared == static_cast<int>(interior.size()));
      /* Not exact even at one rank: `gradzatz` accumulates with atomic adds
         unless UME_SERIAL, so even the reference is reproducible only to
         roundoff. */
      CHECK(worst <= 1e-12 * scale);
    }
  }
}

TEST_CASE("loopback: with its exchanges made, every boundary point has a "
          "unit normal",
    "[loopback]") {
  /* The split of test_partition's "audit: a shared boundary point is not held
     to part of its normal", where the serial transport leaves points without
     one. */
  Brick::Spec spec;
  spec.nx = spec.ny = spec.nz = 3;
  spec.tet_fraction = 1.0;
  Ranks ranks(spec, "roundrobin", 7);

  std::vector<std::ostringstream> report(
      static_cast<std::size_t>(ranks.nparts()));
  std::vector<int> failed(static_cast<std::size_t>(ranks.nparts()), -1);
  ranks.group.run([&](int const r) {
    failed[static_cast<std::size_t>(r)] = SOA_Idx::audit(
        ranks[r], report[static_cast<std::size_t>(r)], SOA_Idx::Audit_Options{})
                                              .failed_checks;
  });
  for (int r = 0; r < ranks.nparts(); ++r) {
    INFO("rank " << r << '\n' << report[static_cast<std::size_t>(r)].str());
    CHECK(failed[static_cast<std::size_t>(r)] == 0);
  }
}

/* ---------------------------- misuse is reported -------------------------- */

TEST_CASE("loopback: a rank that leaves an exchange is reported, not hung",
    "[loopback]") {
  /* `exchange` is collective; a rank that returns early must surface as a
     thrown error rather than leave the others waiting forever. */
  Ranks ranks(mixed_spec(), "slab-x", 2);
  CHECK_THROWS_AS(ranks.group.run([&](int const r) {
    if (r == 0)
      return;
    DBLV_T f(static_cast<std::size_t>(ranks[r].points.size()), 1.0);
    ranks[r].points.gathscat(Ume::Comm::Op::SUM, f);
  }),
      std::runtime_error);
}

TEST_CASE("loopback: a rank that skips an exchange nobody needed it for is "
          "still reported",
    "[loopback]") {
  /* Rank 1 skips an exchange that ranks 0 and 2 complete between themselves,
     so no data is missed; `run` must still report it from the exchange
     counts. */
  Group group(3);
  std::vector<int> got(3, -1);
  auto body = [&](int const r) {
    if (r == 1)
      return;
    Ume::Comm::Neighbors const peer{{r == 0 ? 2 : 0, {0}}};
    Ume::Comm::Buffers<INTV_T> sends(peer), recvs(peer);
    sends.buf[0] = 10 + r;
    group[r].exchange(sends, recvs);
    got[static_cast<std::size_t>(r)] = recvs.buf[0];
  };
  CHECK_THROWS_WITH(group.run(body),
      Catch::Matchers::ContainsSubstring(
          "rank 1 returned after 0 exchange(s) while rank 0 and rank 2 "
          "went on to 1"));
  CHECK(got[0] == 12);
  CHECK(got[2] == 10);
}

TEST_CASE("loopback: what a body throws comes out of run", "[loopback]") {
  Group group(3);
  /* The rank that throws is not the first one to run, so the ones after it
     have to be released by its unwinding rather than by their own progress. */
  CHECK_THROWS_AS(group.run([](int const r) {
    if (r == 1)
      throw std::domain_error("no");
  }),
      std::domain_error);

  /* The Group is reusable afterwards. */
  int ran = 0;
  group.run([&](int const) { ran += 1; });
  CHECK(ran == 3);
}

TEST_CASE("loopback: an aborting rank throws instead of killing the process",
    "[loopback]") {
  Group group(2);
  CHECK_THROWS_AS(group.run([&](int const r) {
    if (r == 0)
      group[r].abort("something a kernel could not cope with");
  }),
      std::runtime_error);
}
