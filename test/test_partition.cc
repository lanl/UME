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
  \file test_partition.cc

  Tests for the partitioning strategies.  What is checked here is the contract
  every method has to keep -- that it covers exactly the real zones, stays
  inside `[0, nparts)`, and balances the weight it was given -- rather than the
  geometry of any one method, so the sweep picks its methods up from
  `Part::methods()` and grows as methods land.
*/

#include "Ume/Brick_Mesh.hh"
#include "Ume/CSR.hh"
#include "Ume/Decompose.hh"
#include "Ume/Global_Ids.hh"
#include "Ume/Partition.hh"
#include "Ume/Partition_Graph.hh"
#include "Ume/Partition_Metrics.hh"
#include "Ume/Partition_Reorder.hh"
#include "Ume/array_types.hh"
#include "Ume/face_area.hh"
#include "Ume/index_map.hh"
#include "Ume/mesh_audit.hh"
#include "Ume/partition_check.hh"
#include <algorithm>
#include <array>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <iterator>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

using namespace Ume;
using Ume::SOA_Idx::Mesh;

namespace {

//! Build a brick, ready to partition
Brick::Stats brick(Brick::Spec const &spec, Mesh &mesh) {
  Ume::attach_serial_transport(mesh);
  return Brick::build(spec, mesh);
}

Brick::Spec mixed_spec() {
  Brick::Spec spec;
  spec.nx = 4;
  spec.ny = 3;
  spec.nz = 2;
  spec.tet_fraction = 0.5;
  return spec;
}

//! The most pieces any one part of `z2r` falls into, in the dual graph
int most_pieces(Part::Zone_Graph const &g, Part::Zone_Map const &z2r) {
  auto const part = [&](int v) {
    return z2r[static_cast<std::size_t>(g.v2z[static_cast<std::size_t>(v)])];
  };
  std::vector<char> seen(static_cast<std::size_t>(g.nverts), 0);
  std::map<int, int> pieces;
  for (int v = 0; v < g.nverts; ++v) {
    if (seen[static_cast<std::size_t>(v)])
      continue;
    seen[static_cast<std::size_t>(v)] = 1;
    pieces[part(v)] += 1;
    std::vector<int> q{v};
    for (std::size_t head = 0; head < q.size(); ++head)
      for (int const u : g.neighbors(q[head]))
        if (!seen[static_cast<std::size_t>(u)] && part(u) == part(v)) {
          seen[static_cast<std::size_t>(u)] = 1;
          q.push_back(u);
        }
  }
  int worst = 0;
  for (auto const &[p, n] : pieces)
    worst = std::max(worst, n);
  return worst;
}

//! Does this method need a library that this build might not have?
bool library_backed(std::string const &name) {
  Part::Method const *const m = Part::find_method(name);
  return m != nullptr && m->requires_pkg != nullptr;
}

//! How heavy and how light `name` is allowed to leave a part
/*! Every method written here splits a sorted order at cumulative-*weight*
    boundaries, so a part is within one zone's weight of the mean and that is
    the bound: a cut can only fall between two zones.

    A library balances approximately to the ratio `Options::imbalance`, and
    no better than one zone's weight, which here is several percent of the
    mean; it is held to the looser of the two.  `metis-rb` halves the graph
    ceil(log2 k) times and each halving can spend a zone's weight. */
std::pair<double, double> balance_bounds(std::string const &name, int nparts,
    double mean, int heaviest, Part::Options const &opt) {
  if (!library_backed(name))
    return {mean - heaviest, mean + heaviest};
  int levels = 1;
  if (name == "metis-rb") {
    levels = 0;
    for (int k = 1; k < nparts; k *= 2)
      ++levels;
    levels = std::max(levels, 1);
  }
  double const grain = levels * static_cast<double>(heaviest);
  return {std::min(mean / opt.imbalance, mean - grain),
      std::max(mean * opt.imbalance, mean + grain)};
}

//! The total weight each part was given
std::vector<long> part_weights(
    Part::Zone_Map const &z2r, std::vector<int> const &wgt, int nparts) {
  std::vector<long> w(static_cast<std::size_t>(nparts), 0);
  for (std::size_t z = 0; z < z2r.size(); ++z)
    if (z2r[z] >= 0)
      w[static_cast<std::size_t>(z2r[z])] += wgt[z];
  return w;
}

} // namespace

TEST_CASE("partition: the method table distinguishes unknown from unavailable",
    "[partition]") {
  auto const names = Part::methods();
  CHECK(!names.empty());

  for (std::string const &n : names) {
    INFO(n);
    Part::Method const *const m = Part::find_method(n);
    REQUIRE(m != nullptr);
    CHECK(m->available);
    CHECK(m->describe != nullptr);
    auto const p = Part::make(n);
    REQUIRE(p != nullptr);
    CHECK(n == p->name());
  }

  /* An unknown name and an unavailable one both fail to construct, but the
     table tells them apart -- which is what lets the driver say "requires
     METIS" rather than "unknown method". */
  CHECK(Part::find_method("no-such-method") == nullptr);
  CHECK(Part::make("no-such-method") == nullptr);

  for (Part::Method const &m : Part::all_methods())
    if (!m.available) {
      INFO(m.name);
      CHECK(m.requires_pkg != nullptr);
      CHECK(Part::make(m.name) == nullptr);
      CHECK(Part::find_method(m.name) != nullptr);
    }
}

TEST_CASE(
    "partition: every method covers the real zones exactly", "[partition]") {
  Mesh mesh;
  brick(mixed_spec(), mesh);
  auto const &zmask = mesh.zones.mask;

  Part::Options opt;
  Part::Zone_Map z2r;
  for (std::string const &name : Part::methods())
    for (int nparts : {1, 2, 3, 4, 7, 8}) {
      INFO(name << " nparts=" << nparts);
      opt.nparts = nparts;
      Part::make(name)->assign(mesh, opt, z2r);

      REQUIRE(z2r.size() == static_cast<std::size_t>(mesh.zones.size()));
      std::vector<int> used(static_cast<std::size_t>(nparts), 0);
      for (int z = 0; z < mesh.zones.size(); ++z) {
        if (zmask[z] >= 1) {
          REQUIRE(z2r[static_cast<std::size_t>(z)] >= 0);
          REQUIRE(z2r[static_cast<std::size_t>(z)] < nparts);
          used[static_cast<std::size_t>(z2r[static_cast<std::size_t>(z)])] += 1;
        } else {
          /* Boundary zones follow their real zone, which is the
             decomposition's business rather than the strategy's. */
          CHECK(z2r[static_cast<std::size_t>(z)] == -1);
        }
      }
      /* There are far more zones than parts here, so nothing may be empty. */
      CHECK(std::ranges::none_of(used, [](int n) { return n == 0; }));
    }
}

TEST_CASE(
    "partition: the degenerate part counts have one answer", "[partition]") {
  /* `Partitioner::assign()` answers one part, and no more zones than parts,
     before any method runs, so every method gives what its doc comment
     promises: all to part 0, or the i'th real zone to part i. */
  Brick::Spec spec;
  spec.nx = 3;
  spec.ny = 1;
  spec.nz = 1;
  Mesh mesh;
  brick(spec, mesh);
  auto const &zmask = mesh.zones.mask;
  std::vector<int> const real = Part::real_zones(mesh);
  REQUIRE(real.size() == 3);
  /* The brick has boundary zones too, or the -1 check below would be empty. */
  REQUIRE(real.size() < static_cast<std::size_t>(mesh.zones.size()));

  Part::Options opt;
  Part::Zone_Map z2r;
  for (std::string const &name : Part::methods())
    for (int nparts : {1, 3, 4, 7}) {
      INFO(name << " nparts=" << nparts);
      opt.nparts = nparts;
      REQUIRE_NOTHROW(Part::make(name)->assign(mesh, opt, z2r));
      REQUIRE(z2r.size() == static_cast<std::size_t>(mesh.zones.size()));

      std::vector<int> got;
      for (int const z : real)
        got.push_back(z2r[static_cast<std::size_t>(z)]);
      if (nparts == 1)
        CHECK(got == std::vector<int>{0, 0, 0});
      else
        CHECK(got == std::vector<int>{0, 1, 2});

      for (int z = 0; z < mesh.zones.size(); ++z)
        if (zmask[z] < 1)
          CHECK(z2r[static_cast<std::size_t>(z)] == -1);
    }
}

TEST_CASE(
    "partition: the split balances the weight it was given", "[partition]") {
  Mesh mesh;
  brick(mixed_spec(), mesh);

  Part::Options opt;
  Part::Zone_Map z2r;
  for (auto vwgt : {Part::Vertex_Weight::UNIT, Part::Vertex_Weight::CORNERS,
           Part::Vertex_Weight::SIDES}) {
    opt.vwgt = vwgt;
    std::vector<int> const wgt = Part::zone_weights(mesh, opt);
    long const total = std::accumulate(wgt.begin(), wgt.end(), 0L);
    REQUIRE(total > 0);

    for (std::string const &name : Part::methods())
      for (int nparts : {2, 3, 4, 8}) {
        INFO(
            name << " nparts=" << nparts << " vwgt=" << static_cast<int>(vwgt));
        opt.nparts = nparts;
        Part::make(name)->assign(mesh, opt, z2r);

        auto const w = part_weights(z2r, wgt, nparts);
        CHECK(std::accumulate(w.begin(), w.end(), 0L) == total);

        int const heaviest = *std::ranges::max_element(wgt);
        double const mean = static_cast<double>(total) / nparts;
        auto const [lo, hi] = balance_bounds(name, nparts, mean, heaviest, opt);
        CHECK(static_cast<double>(*std::ranges::max_element(w)) <= hi);
        CHECK(static_cast<double>(*std::ranges::min_element(w)) >= lo);
      }
  }
}

TEST_CASE("partition: a slab is contiguous along its axis", "[partition]") {
  Mesh mesh;
  brick(mixed_spec(), mesh);
  auto const &zcoord = Part::zone_centroids(mesh);
  auto const &zmask = mesh.zones.mask;

  Part::Options opt;
  opt.nparts = 3;
  Part::Zone_Map z2r;

  for (std::size_t axis = 0; axis < 3; ++axis) {
    char const *const name = (axis == 0) ? "slab-x"
        : (axis == 1)                    ? "slab-y"
                                         : "slab-z";
    INFO(name);
    Part::make(name)->assign(mesh, opt, z2r);

    /* Part numbers rise monotonically along the axis, so each part is a
       contiguous stack of zones.  The test has to order ties the same way
       `split_sorted` does: several zones of one Kuhn-subdivided cell share a
       centroid coordinate exactly, and such a tie group can and does straddle
       a cut, so comparing bare coordinates would be comparing overlapping
       closed intervals. */
    std::vector<int> order = Part::real_zones(mesh);
    std::ranges::sort(order, [&zcoord, axis](int a, int b) {
      double const ka = zcoord[static_cast<std::size_t>(a)][axis];
      double const kb = zcoord[static_cast<std::size_t>(b)][axis];
      return ka != kb ? ka < kb : a < b;
    });
    CHECK(std::ranges::is_sorted(
        order, {}, [&z2r](int z) { return z2r[static_cast<std::size_t>(z)]; }));
  }
}

TEST_CASE("partition: the grid shape follows the mesh extents", "[partition]") {
  using Dims = std::array<int, 3>;
  using Extent = std::array<double, 3>;

  /* Whatever the shape and however many axes may be cut, the grid has to
     account for every part: a `dims` whose product is less than `nparts`
     silently produces empty ranks. */
  for (int n : {1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 16, 17, 24, 36, 64, 1000})
    for (Extent const &ext : {Extent{1.0, 1.0, 1.0}, Extent{4.0, 2.0, 1.0},
             Extent{0.0, 3.0, 0.0}, Extent{0.0, 0.0, 0.0}})
      for (int naxes : {1, 2, 3}) {
        INFO("nparts=" << n << " naxes=" << naxes);
        Dims const d = Part::dims_create(n, ext, naxes);
        CHECK(d[0] * d[1] * d[2] == n);
        CHECK(std::ranges::all_of(d, [](int k) { return k >= 1; }));
      }

  /* A cube divides evenly; a long mesh divides along its length; a prime
     count has nowhere to go but one axis. */
  CHECK(Part::dims_create(8, Extent{1.0, 1.0, 1.0}) == Dims{2, 2, 2});
  CHECK(Part::dims_create(4, Extent{4.0, 1.0, 1.0}) == Dims{4, 1, 1});
  CHECK(Part::dims_create(7, Extent{1.0, 1.0, 1.0}) == Dims{7, 1, 1});
  CHECK(Part::dims_create(12, Extent{4.0, 2.0, 1.0}) == Dims{6, 2, 1});

  /* A single-cell-thick mesh has no extent to cut along its third axis, and
     cutting it there would buy communication for nothing. */
  CHECK(Part::dims_create(8, Extent{3.0, 3.0, 0.0}) == Dims{4, 2, 1});

  /* `pencil` is `block` less its shortest axis, and the shortest axis is the
     one with the least extent rather than the last one. */
  CHECK(Part::dims_create(4, Extent{1.0, 2.0, 3.0}, 2) == Dims{1, 2, 2});
  CHECK(Part::dims_create(4, Extent{1.0, 2.0, 3.0}, 1) == Dims{1, 1, 4});
}

TEST_CASE("partition: a pencil spans the shortest axis", "[partition]") {
  /* 4x4x2 divided four ways puts both cuts on the long axes, and both of them
     fall between coordinate planes rather than inside one, so the columns are
     exact: every zone of a column belongs to one part. */
  Brick::Spec spec;
  spec.nx = 4;
  spec.ny = 4;
  spec.nz = 2;
  Mesh mesh;
  brick(spec, mesh);
  auto const &zcoord = Part::zone_centroids(mesh);

  Part::Options opt;
  opt.nparts = 4;
  Part::Zone_Map z2r;
  Part::make("pencil")->assign(mesh, opt, z2r);

  std::map<std::pair<double, double>, int> column;
  for (int const z : Part::real_zones(mesh)) {
    auto const u = static_cast<std::size_t>(z);
    std::pair<double, double> const xy{zcoord[u][0], zcoord[u][1]};
    auto const it = column.emplace(xy, z2r[u]).first;
    INFO("zone " << z << " at (" << xy.first << ", " << xy.second << ')');
    CHECK(it->second == z2r[u]);
  }
  CHECK(column.size() == 16);
}

TEST_CASE(
    "partition: boxes cost less to communicate than slabs", "[partition]") {
  /* Four slabs of a 4x4x4 brick cut three whole 4x4 planes; four boxes cut
     one plane and half of another, so they share less surface. */
  constexpr int NPARTS = 4;
  Brick::Spec spec;
  spec.nx = 4;
  spec.ny = 4;
  spec.nz = 4;
  Mesh mesh;
  brick(spec, mesh);

  Part::Options opt;
  opt.nparts = NPARTS;
  auto measure = [&](char const *method) {
    Part::Zone_Map z2r;
    Part::make(method)->assign(mesh, opt, z2r);
    return Part::measure(
        mesh, Part::build_decomposition(mesh, std::move(z2r), NPARTS));
  };
  Part::Metrics const box = measure("block");
  Part::Metrics const slab = measure("slab-x");

  CHECK(box.cut_faces < slab.cut_faces);
  CHECK(box.kinds[Part::POINT].duplicated < slab.kinds[Part::POINT].duplicated);
  CHECK(box.total_comm_elems() < slab.total_comm_elems());
  CHECK(box.max_surface_to_volume < slab.max_surface_to_volume);

  /* Cheaper communication is only worth having if the parts are still even:
     both methods cut at weight boundaries, so a brick of identical hexes
     divides exactly. */
  CHECK(box.kinds[Part::ZONE].imbalance == 1.0);
}

TEST_CASE("partition: the principal axis follows the cloud", "[partition]") {
  using Catch::Approx;

  /* A point cloud, unlike a mesh, has an exactly known principal axis. */
  auto axis_of = [](std::vector<Vec3> const &cloud) {
    std::vector<int> v(cloud.size());
    std::iota(v.begin(), v.end(), 0);
    return Part::principal_axis(v, cloud, {});
  };
  auto line = [](Vec3 const &dir, int n) {
    std::vector<Vec3> cloud;
    for (int i = -n; i <= n; ++i)
      cloud.push_back(Vec3{{dir[0] * i, dir[1] * i, dir[2] * i}});
    return cloud;
  };

  double const r2 = std::sqrt(0.5);
  CHECK(axis_of(line(Vec3{{1.0, 0.0, 0.0}}, 4))[0] == Approx(1.0));
  CHECK(axis_of(line(Vec3{{0.0, 0.0, 1.0}}, 4))[2] == Approx(1.0));

  /* The point of the method: a direction no coordinate axis is near. */
  Vec3 const diag = axis_of(line(Vec3{{r2, r2, 0.0}}, 4));
  CHECK(diag[0] == Approx(r2));
  CHECK(diag[1] == Approx(r2));
  CHECK(diag[2] == Approx(0.0).margin(1e-15));

  /* An eigenvector is only defined up to sign, so the same line traversed the
     other way has to give the same answer rather than its negation. */
  Vec3 const back = axis_of(line(Vec3{{-r2, -r2, 0.0}}, 4));
  CHECK(back[0] == Approx(diag[0]));
  CHECK(back[1] == Approx(diag[1]));

  /* Longest wins, not first: a slab spread wide in y and narrow in x. */
  std::vector<Vec3> slab;
  for (int i = -1; i <= 1; ++i)
    for (int j = -8; j <= 8; ++j)
      slab.push_back(
          Vec3{{static_cast<double>(i), static_cast<double>(j), 0.0}});
  CHECK(axis_of(slab)[1] == Approx(1.0));

  /* No variance at all -- one zone, or several sharing a centroid -- has no
     principal axis to find, and must still come back with a usable direction
     rather than a NaN. */
  for (std::vector<Vec3> const &degenerate :
      {std::vector<Vec3>{Vec3{{3.0, 4.0, 5.0}}},
          std::vector<Vec3>(4, Vec3{{3.0, 4.0, 5.0}})}) {
    Vec3 const d = axis_of(degenerate);
    CHECK(std::isfinite(d[0]));
    CHECK(d[0] * d[0] + d[1] * d[1] + d[2] * d[2] == Approx(1.0));
  }
}

TEST_CASE("partition: an inertial cut follows a mesh the axes do not",
    "[partition]") {
  /* A long thin brick turned 45 degrees about z has the same extent along x
     as along y, so every coordinate axis `rcb` can pick cuts the mesh
     diagonally; the cut normal to the principal axis is the small
     cross-section. */
  constexpr int NPARTS = 2;
  Brick::Spec spec;
  spec.nx = 12;
  spec.ny = 4;
  spec.nz = 2;
  Mesh mesh;
  brick(spec, mesh);

  /* Rotate the stored coordinates before anything derived from them is asked
     for -- the Datastore never invalidates a derived array. */
  double const c = std::cos(std::atan(1.0)), s = std::sin(std::atan(1.0));
  for (Vec3 &p : mesh.ds->access_vec3v("pcoord")) {
    double const x = p[0], y = p[1];
    p[0] = c * x - s * y;
    p[1] = s * x + c * y;
  }

  auto const &zcoord = Part::zone_centroids(mesh);
  std::array<double, 3> const ext =
      Part::centroid_extent(Part::real_zones(mesh), zcoord);
  REQUIRE(ext[0] == Catch::Approx(ext[1]).epsilon(1e-12));
  CHECK(Part::principal_axis(Part::real_zones(mesh), zcoord, {})[0] ==
      Catch::Approx(c));

  Part::Options opt;
  opt.nparts = NPARTS;
  auto measure = [&](char const *method) {
    Part::Zone_Map z2r;
    Part::make(method)->assign(mesh, opt, z2r);
    return Part::measure(
        mesh, Part::build_decomposition(mesh, std::move(z2r), NPARTS));
  };
  Part::Metrics const inertial = measure("rib");
  Part::Metrics const coordinate = measure("rcb");

  CHECK(inertial.cut_faces < coordinate.cut_faces);
  CHECK(inertial.kinds[Part::POINT].duplicated <
      coordinate.kinds[Part::POINT].duplicated);
  CHECK(inertial.total_comm_elems() < coordinate.total_comm_elems());

  /* Both still divide the work evenly; the whole difference is the surface. */
  CHECK(inertial.kinds[Part::ZONE].imbalance == 1.0);
  CHECK(coordinate.kinds[Part::ZONE].imbalance == 1.0);
}

TEST_CASE("partition: the two bisections agree on an axis-aligned mesh",
    "[partition]") {
  /* The principal axis of a box of zones is exactly its longest coordinate
     axis, so `rib` must reproduce `rcb` bit for bit: a diagonal covariance
     has to give a clean coordinate direction, or the tie-breaking wanders.
     Only power-of-two counts keep every piece a box; a cut inside a column
     leaves a stepped piece whose principal axis is legitimately oblique. */
  Brick::Spec spec;
  spec.nx = 4;
  spec.ny = 4;
  spec.nz = 4;
  Mesh mesh;
  brick(spec, mesh);

  Part::Options opt;
  Part::Zone_Map rcb, rib;
  for (int nparts : {1, 2, 4, 8}) {
    INFO("nparts=" << nparts);
    opt.nparts = nparts;
    Part::make("rcb")->assign(mesh, opt, rcb);
    Part::make("rib")->assign(mesh, opt, rib);
    CHECK(rcb == rib);
  }
}

TEST_CASE(
    "partition: the two curves differ in exactly one property", "[partition]") {
  /* Both curves are bijections onto `[0, 8^bits)`.  Hilbert always steps to a
     neighbouring cell; Z-order jumps the width of the block it leaves at each
     power-of-two boundary.  At the production 21 bits the lattice has 2^63
     cells, hence the small `bits` here. */
  for (int bits : {1, 2, 3}) {
    INFO("bits=" << bits);
    int const n = 1 << bits;
    auto const cells = static_cast<std::size_t>(n) * n * n;

    for (bool hilbert : {false, true}) {
      INFO((hilbert ? "hilbert" : "morton"));
      std::map<std::uint64_t, std::array<int, 3>> seen;
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          for (int k = 0; k < n; ++k) {
            std::array<std::uint32_t, 3> const q{static_cast<std::uint32_t>(i),
                static_cast<std::uint32_t>(j), static_cast<std::uint32_t>(k)};
            std::uint64_t const h = hilbert ? Part::hilbert_index(q, bits)
                                            : Part::morton_index(q, bits);
            INFO("at (" << i << ", " << j << ", " << k << ')');
            REQUIRE(h < cells);
            REQUIRE(seen.emplace(h, std::array<int, 3>{i, j, k}).second);
          }
      REQUIRE(seen.size() == cells);

      /* `std::map` walks in index order, so consecutive entries are
         consecutive points of the curve. */
      int longest = 0;
      auto prev = seen.begin()->second;
      for (auto const &[h, p] : seen) {
        longest = std::max(longest,
            std::abs(p[0] - prev[0]) + std::abs(p[1] - prev[1]) +
                std::abs(p[2] - prev[2]));
        prev = p;
      }
      CHECK(longest == (hilbert ? 1 : 2 * n - 1));
    }
  }

  /* The interleave puts x in the high bit of each triple, which is the
     ordering `hilbert_index` reads its transpose out in. */
  CHECK(Part::morton_index({1, 0, 0}, 1) == 4);
  CHECK(Part::morton_index({0, 1, 0}, 1) == 2);
  CHECK(Part::morton_index({0, 0, 1}, 1) == 1);
}

TEST_CASE("partition: a curve cuts a cube into octants", "[partition]") {
  /* The first eight blocks of either curve are the octants, so both must
     produce exactly `block`'s zones.  Part numbering does not matter, so the
     parts are compared as a set. */
  Brick::Spec spec;
  spec.nx = 4;
  spec.ny = 4;
  spec.nz = 4;
  Mesh mesh;
  brick(spec, mesh);

  auto parts_of = [&](char const *method) {
    Part::Options opt;
    opt.nparts = 8;
    Part::Zone_Map z2r;
    Part::make(method)->assign(mesh, opt, z2r);
    std::vector<std::vector<int>> parts(8);
    for (int const z : Part::real_zones(mesh))
      parts[static_cast<std::size_t>(z2r[static_cast<std::size_t>(z)])]
          .push_back(z);
    std::ranges::sort(parts);
    return parts;
  };
  auto const blocks = parts_of("block");
  REQUIRE(blocks.front().size() == 8);
  CHECK(parts_of("morton") == blocks);
  CHECK(parts_of("hilbert") == blocks);
}

TEST_CASE("partition: the Hilbert curve's runs beat the Z-order curve's",
    "[partition]") {
  /* Where the part count divides the curve into whole blocks the two agree
     (the octant test), so compare at counts that cut inside a block.  A
     single count can go either way (n=6 favours Morton), so the sweep is
     summed. */
  Brick::Spec spec;
  spec.nx = 8;
  spec.ny = 8;
  spec.nz = 8;
  Mesh mesh;
  brick(spec, mesh);

  auto measure = [&](char const *method, int nparts) {
    Part::Options opt;
    opt.nparts = nparts;
    Part::Zone_Map z2r;
    Part::make(method)->assign(mesh, opt, z2r);
    return Part::measure(
        mesh, Part::build_decomposition(mesh, std::move(z2r), nparts));
  };

  long morton = 0, hilbert = 0;
  for (int nparts : {3, 5, 6, 7, 9, 10, 11, 12}) {
    Part::Metrics const m = measure("morton", nparts);
    Part::Metrics const h = measure("hilbert", nparts);
    morton += m.kinds[Part::POINT].duplicated;
    hilbert += h.kinds[Part::POINT].duplicated;

    /* Either curve beats slabs only from four parts on: three parts of a cube
       are best cut by the two planes a slab stack makes. */
    if (nparts >= 4) {
      Part::Metrics const s = measure("slab-x", nparts);
      INFO("nparts=" << nparts);
      CHECK(m.kinds[Part::POINT].duplicated < s.kinds[Part::POINT].duplicated);
      CHECK(h.kinds[Part::POINT].duplicated < s.kinds[Part::POINT].duplicated);
      CHECK(h.max_surface_to_volume < s.max_surface_to_volume);
    }
  }
  CHECK(hilbert < morton);
}

TEST_CASE("partition: round robin deals one zone at a time", "[partition]") {
  /* The deal runs over the real zones, not the raw zone index.  A brick
     appends its boundary zones after the real ones, so this test alone
     cannot tell the two apart. */
  Mesh mesh;
  brick(mixed_spec(), mesh);
  std::vector<int> const v = Part::real_zones(mesh);

  Part::Options opt;
  Part::Zone_Map z2r;
  for (int nparts : {1, 2, 3, 4, 7, 8}) {
    INFO("nparts=" << nparts);
    opt.nparts = nparts;
    Part::make("roundrobin")->assign(mesh, opt, z2r);

    for (std::size_t i = 0; i < v.size(); ++i)
      REQUIRE(z2r[static_cast<std::size_t>(v[i])] ==
          static_cast<int>(i % static_cast<std::size_t>(nparts)));

    /* Dealing balances the count exactly, not the weight. */
    std::vector<long> n(static_cast<std::size_t>(nparts), 0);
    for (int const z : v)
      n[static_cast<std::size_t>(z2r[static_cast<std::size_t>(z)])] += 1;
    CHECK(*std::ranges::max_element(n) - *std::ranges::min_element(n) <= 1);
  }
}

TEST_CASE(
    "partition: a scattered partition pays for its scattering", "[partition]") {
  /* The brick is 5 wide against 8 parts so that neither method's period can
     line up with the mesh's rows (see the aliasing test below). */
  constexpr int NPARTS = 8;
  Brick::Spec spec;
  spec.nx = 5;
  spec.ny = 4;
  spec.nz = 4;
  Mesh mesh;
  brick(spec, mesh);

  Part::Options opt;
  opt.nparts = NPARTS;
  auto measure = [&](char const *method) {
    Part::Zone_Map z2r;
    Part::make(method)->assign(mesh, opt, z2r);
    return Part::measure(
        mesh, Part::build_decomposition(mesh, std::move(z2r), NPARTS));
  };
  Part::Metrics const box = measure("block");
  Part::Metrics const rr = measure("roundrobin");
  Part::Metrics const rnd = measure("random");

  /* How many faces have a real zone on each side is a property of the mesh,
     so the three methods are competing over the same denominator. */
  long const interior = box.interior_faces;
  for (Part::Metrics const *m : {&rr, &rnd}) {
    REQUIRE(m->interior_faces == interior);
    CHECK(m->kinds[Part::POINT].duplicated >
        2 * box.kinds[Part::POINT].duplicated);
    /* Every point a rank holds is on a cut, which is the limit a
       decomposition degrades to and the thing surface-to-volume measures. */
    CHECK(m->max_surface_to_volume == 1.0);
  }
  CHECK(box.cut_faces * 2 < interior);

  /* `roundrobin` cuts every interior face there is, and does so structurally
     rather than by luck: two zones share a face only if their positions in the
     deal differ by 1, by `nx`, or by `nx * ny`, and none of 1, 5 or 20 is a
     multiple of 8.  `random` gets most of the way there without the
     arithmetic. */
  CHECK(rr.cut_faces == interior);
  CHECK(rnd.cut_faces * 4 > interior * 3);

  /* `random` makes every rank talk to every other; `roundrobin`'s periodic
     deal does not guarantee that. */
  CHECK(rnd.mean_neighbors == static_cast<double>(NPARTS - 1));
  CHECK(rr.mean_neighbors > box.mean_neighbors);
}

TEST_CASE("partition: round robin aliases against the mesh it deals over",
    "[partition]") {
  /* `roundrobin` is the worst case only over a sweep of part counts.  When
     `nparts` divides the row length `nx`, every zone of a part lands at the
     same x: the deal is exactly a slab stack, and it beats `block` on
     neighbor count. */
  constexpr int NPARTS = 4;
  Brick::Spec spec;
  spec.nx = NPARTS;
  spec.ny = 4;
  spec.nz = 4;
  Mesh mesh;
  brick(spec, mesh);

  Part::Options opt;
  opt.nparts = NPARTS;
  Part::Zone_Map rr, slab;
  Part::make("roundrobin")->assign(mesh, opt, rr);
  Part::make("slab-x")->assign(mesh, opt, slab);
  CHECK(rr == slab);

  auto measure = [&](Part::Zone_Map z2r) {
    return Part::measure(
        mesh, Part::build_decomposition(mesh, std::move(z2r), NPARTS));
  };
  Part::Zone_Map box;
  Part::make("block")->assign(mesh, opt, box);
  Part::Metrics const m_rr = measure(std::move(rr));
  Part::Metrics const m_box = measure(std::move(box));

  /* A stack of slabs still moves more points than a grid of boxes; what it
     wins is that each slab has only two neighbors. */
  CHECK(
      m_rr.kinds[Part::POINT].duplicated > m_box.kinds[Part::POINT].duplicated);
  CHECK(m_rr.max_neighbors < m_box.max_neighbors);
}

TEST_CASE("partition: the seed alone decides the shuffle", "[partition]") {
  /* The shuffle is hand-rolled rather than `std::shuffle` so that a seed also
     reproduces across standard libraries, which no test here can check. */
  Mesh mesh;
  brick(mixed_spec(), mesh);

  Part::Options opt;
  opt.nparts = 4;
  Part::Zone_Map a, b, c;
  Part::make("random")->assign(mesh, opt, a);
  Part::make("random")->assign(mesh, opt, b);
  CHECK(a == b);

  opt.seed += 1;
  Part::make("random")->assign(mesh, opt, c);
  CHECK(a != c);

  /* A different seed has to give a different *shuffle*, not merely a
     relabelling of the same parts: the point of the option is to sample the
     method, so the zones that share a part must change too. */
  std::vector<int> const v = Part::real_zones(mesh);
  bool split_differently = false;
  for (std::size_t i = 0; i < v.size() && !split_differently; ++i)
    for (std::size_t j = i + 1; j < v.size(); ++j) {
      auto const [x, y] = std::pair{v[i], v[j]};
      bool const together_a =
          a[static_cast<std::size_t>(x)] == a[static_cast<std::size_t>(y)];
      bool const together_c =
          c[static_cast<std::size_t>(x)] == c[static_cast<std::size_t>(y)];
      if (together_a != together_c) {
        split_differently = true;
        break;
      }
    }
  CHECK(split_differently);
}

TEST_CASE(
    "partition: the dual graph is the mesh's own adjacency", "[partition]") {
  /* `bfs` and the library methods consume these arrays directly: a symmetric
     CSR over the real zones only, with ascending rows and no self loops. */
  for (Brick::Spec const &spec : {[] {
                                    Brick::Spec s;
                                    s.nx = 4;
                                    s.ny = 3;
                                    s.nz = 2;
                                    return s;
                                  }(),
           [] {
             Brick::Spec s;
             s.nx = 3;
             s.ny = 3;
             s.nz = 2;
             s.tet_fraction = 0.5;
             return s;
           }(),
           [] {
             Brick::Spec s;
             s.nx = 3;
             s.ny = 2;
             s.nz = 2;
             s.tet_fraction = 1.0;
             s.boundary = Brick::Boundary_Style::PHANTOM_SIDES_ONLY;
             return s;
           }()}) {
    INFO(spec.nx << 'x' << spec.ny << 'x' << spec.nz
                 << " tets=" << spec.tet_fraction);
    Mesh mesh;
    brick(spec, mesh);
    Part::Options opt;
    Part::Zone_Graph const g = Part::build_zone_graph(mesh, opt);

    std::vector<int> const v = Part::real_zones(mesh);
    REQUIRE(g.nverts == static_cast<int>(v.size()));
    REQUIRE(g.v2z == v);
    for (int z = 0; z < mesh.zones.size(); ++z)
      REQUIRE(g.z2v[static_cast<std::size_t>(z)] ==
          (mesh.zones.mask[z] >= 1
                  ? static_cast<int>(std::ranges::find(v, z) - v.begin())
                  : -1));

    REQUIRE(g.xadj.front() == 0);
    REQUIRE(g.xadj.back() == static_cast<int>(g.adjncy.size()));
    REQUIRE(g.adjwgt.size() == g.adjncy.size());
    REQUIRE(std::ranges::is_sorted(g.xadj));

    std::vector<int> const wgt = Part::zone_weights(mesh, opt);
    for (int a = 0; a < g.nverts; ++a) {
      INFO("vertex " << a);
      REQUIRE(g.vwgt[static_cast<std::size_t>(a)] ==
          wgt[static_cast<std::size_t>(g.v2z[static_cast<std::size_t>(a)])]);
      std::span<int const> const nbr = g.neighbors(a);
      std::span<int const> const w = g.weights(a);
      REQUIRE(std::ranges::is_sorted(nbr));
      REQUIRE(std::ranges::adjacent_find(nbr) == nbr.end());
      for (std::size_t i = 0; i < nbr.size(); ++i) {
        int const b = nbr[i];
        REQUIRE(b != a);
        REQUIRE(w[i] > 0);
        /* An edge has to be there in both directions carrying the same
           weight, or a partitioner would see two different meshes depending
           on which end it looked from. */
        std::span<int const> const back = g.neighbors(b);
        auto const it = std::ranges::find(back, a);
        REQUIRE(it != back.end());
        REQUIRE(
            g.weights(b)[static_cast<std::size_t>(it - back.begin())] == w[i]);
      }
    }

    /* The edges are the faces with a real zone on each side, which
       `Partition_Metrics` counts independently.  Equality also assumes no
       two zones here share two faces. */
    Part::Metrics const m = Part::measure(mesh,
        Part::build_decomposition(mesh,
            Part::Zone_Map(static_cast<std::size_t>(mesh.zones.size()), 0), 1));
    CHECK(static_cast<long>(g.adjncy.size()) == 2 * m.interior_faces);
  }
}

TEST_CASE("partition: the dual graph weighs the edges it was asked to",
    "[partition]") {
  /* The cells are not cubes, so the three choices give different graphs. */
  Brick::Spec spec;
  spec.nx = spec.ny = spec.nz = 3;
  spec.dx = 1.0;
  spec.dy = 2.0;
  spec.dz = 4.0;
  Mesh mesh;
  brick(spec, mesh);

  /* A brick numbers its cells `x + nx * (y + ny * z)`, so the gap between two
     neighbors names the axis the face between them is normal to. */
  auto axis_of = [&spec](int gap) {
    if (gap == 1)
      return 0;
    return gap == spec.nx ? 1 : 2;
  };

  Part::Options opt;
  for (auto ewgt : {Part::Edge_Weight::UNIT, Part::Edge_Weight::FACE_POINTS,
           Part::Edge_Weight::FACE_AREA}) {
    INFO("ewgt=" << static_cast<int>(ewgt));
    opt.ewgt = ewgt;
    Part::Zone_Graph const g = Part::build_zone_graph(mesh, opt);

    /* Areas are scaled with the largest face at `AREA_SCALE`, and here the
       largest is the one normal to x: 2 by 4 against 1 by 4 and 1 by 2. */
    std::array<int, 3> const want{1, 1, 1};
    std::array<int, 3> const want_area{
        Part::AREA_SCALE, Part::AREA_SCALE / 2, Part::AREA_SCALE / 4};

    for (int a = 0; a < g.nverts; ++a) {
      std::span<int const> const nbr = g.neighbors(a);
      std::span<int const> const w = g.weights(a);
      for (std::size_t i = 0; i < nbr.size(); ++i) {
        int const axis = axis_of(std::abs(g.v2z[static_cast<std::size_t>(a)] -
            g.v2z[static_cast<std::size_t>(nbr[i])]));
        INFO("edge " << a << "-" << nbr[i] << " axis " << axis);
        switch (ewgt) {
        case Part::Edge_Weight::UNIT:
          REQUIRE(w[i] == want[static_cast<std::size_t>(axis)]);
          break;
        case Part::Edge_Weight::FACE_POINTS:
          REQUIRE(w[i] == 4); //!< every face of a hex brick is a quad
          break;
        case Part::Edge_Weight::FACE_AREA:
          REQUIRE(w[i] == want_area[static_cast<std::size_t>(axis)]);
          break;
        }
      }
    }
  }
}

TEST_CASE("partition: the hypergraph is the points over the real zones",
    "[partition]") {
  /* Checked against `m:p>zs` and the structure the C API requires: row
     starts monotone from 0, pins in range, ascending and distinct. */
  Mesh mesh;
  brick(mixed_spec(), mesh);
  auto const &zmask = mesh.zones.mask;
  auto const &p2zs = mesh.ds->caccess_intrr("m:p>zs");

  Part::Options opt;
  Part::Zone_Hypergraph const h = Part::build_zone_hypergraph(mesh, opt);
  std::vector<int> const real = Part::real_zones(mesh);
  REQUIRE(h.nverts == static_cast<int>(real.size()));
  REQUIRE(h.v2z == real);
  REQUIRE(h.net_index.size() == static_cast<std::size_t>(h.nnets) + 1);
  REQUIRE(h.net_index.front() == 0);
  REQUIRE(h.net_index.back() == h.net_pins.size());
  REQUIRE(h.netwgt == std::vector<int>(static_cast<std::size_t>(h.nnets), 1));
  REQUIRE(h.vwgt.size() == static_cast<std::size_t>(h.nverts));
  CHECK(std::ranges::is_sorted(h.net2p));

  /* The vertex weights are the zone weights, floored at 1 so that no
     partitioner has to divide by a zero total. */
  std::vector<int> const zwgt = Part::zone_weights(mesh, opt);
  for (int v = 0; v < h.nverts; ++v) {
    int const z = h.v2z[static_cast<std::size_t>(v)];
    REQUIRE(h.vwgt[static_cast<std::size_t>(v)] ==
        std::max(1, zwgt[static_cast<std::size_t>(z)]));
  }

  //! The real zones touching point `p`, as vertices, ascending and distinct
  auto want_pins = [&](int p) {
    std::set<int> s;
    for (int const z : p2zs[p])
      if (zmask[z] >= 1)
        s.insert(h.z2v[static_cast<std::size_t>(z)]);
    return std::vector<int>(s.begin(), s.end());
  };

  int net = 0;
  for (int p = 0; p < mesh.points.size(); ++p) {
    std::vector<int> const want = want_pins(p);
    /* A point that only one real zone touches is a net no cut can separate,
       so it is left out -- and on a brick this small that is most of them:
       only the interior points have two zones or more. */
    if (want.size() < 2)
      continue;
    INFO("point " << p);
    REQUIRE(net < h.nnets);
    CHECK(h.net2p[static_cast<std::size_t>(net)] == p);
    std::span<int const> const pins = h.pins(net);
    CHECK(std::vector<int>(pins.begin(), pins.end()) == want);
    ++net;
  }
  CHECK(net == h.nnets);
  CHECK(h.nnets < mesh.points.size()); //!< the surface really was dropped
}

TEST_CASE(
    "partition: growing a part never looks at a coordinate", "[partition]") {
  /* `bfs` sees only which zones share a face, so moving the points anywhere
     must not change its answer. */
  constexpr int NPARTS = 8;
  Brick::Spec spec;
  spec.nx = 8;
  spec.ny = 6;
  spec.nz = 4;
  Mesh plain, moved;
  brick(spec, plain);
  brick(spec, moved);

  /* Before anything derived is asked for -- the Datastore never invalidates.
     Not a rotation: the axes are permuted and stretched too, so no ordering
     by any coordinate survives. */
  for (Vec3 &p : moved.ds->access_vec3v("pcoord")) {
    Vec3 const q = p;
    p[0] = 3.0 * q[2] + 0.5;
    p[1] = -q[0];
    p[2] = 2.0 * q[1];
  }

  Part::Options opt;
  opt.nparts = NPARTS;
  Part::Zone_Map grown_a, grown_b, sliced_a, sliced_b;
  Part::make("slab-x")->assign(plain, opt, sliced_a);
  Part::make("slab-x")->assign(moved, opt, sliced_b);
  CHECK(sliced_a != sliced_b); //!< which is what makes the checks below mean it

  /* The refinement reads the same dual graph the growth does, so it inherits
     the property rather than being given it. */
  for (char const *method : {"bfs", "bfs-kl"}) {
    INFO(method);
    Part::make(method)->assign(plain, opt, grown_a);
    Part::make(method)->assign(moved, opt, grown_b);
    CHECK(grown_a == grown_b);
  }
}

TEST_CASE("partition: a grown part comes out in one piece", "[partition]") {
  /* Not a theorem: a bisection's remainder can fall in two, so both the
     property and its limit are pinned. */
  Brick::Spec spec;
  spec.nx = 8;
  spec.ny = 6;
  spec.nz = 4;
  Mesh mesh;
  brick(spec, mesh);

  Part::Options opt;
  Part::Zone_Graph const g = Part::build_zone_graph(mesh, opt);
  for (int nparts = 2; nparts <= 32; ++nparts) {
    INFO("nparts=" << nparts);
    opt.nparts = nparts;
    /* Refinement ignores connectedness, but a zone whose removal would split
       a part has few edges inside it and is rarely worth swapping; `bfs-kl`
       is held to the same bound as `bfs`. */
    for (char const *method : {"bfs", "bfs-kl"}) {
      INFO(method);
      Part::Zone_Map z2r;
      Part::make(method)->assign(mesh, opt, z2r);
      CHECK(most_pieces(g, z2r) <= (nparts <= 12 ? 1 : 2));
    }
  }
}

TEST_CASE(
    "partition: a grown cut competes with a geometric one", "[partition]") {
  /* On a brick, matching `block` is the most a coordinate-blind method can
     do.  The greedy grows a shell before a slab, so a cut can settle on the
     wrong one of a piece's two natural planes; hence a ratio bound. */
  Brick::Spec spec;
  spec.nx = 8;
  spec.ny = 6;
  spec.nz = 4;
  Mesh mesh;
  brick(spec, mesh);

  Part::Options opt;
  auto measure = [&](char const *method, int nparts) {
    opt.nparts = nparts;
    Part::Zone_Map z2r;
    Part::make(method)->assign(mesh, opt, z2r);
    return Part::measure(
        mesh, Part::build_decomposition(mesh, std::move(z2r), nparts));
  };

  for (int nparts : {2, 3, 4, 8, 16}) {
    INFO("nparts=" << nparts);
    Part::Metrics const grown = measure("bfs", nparts);
    Part::Metrics const box = measure("block", nparts);

    /* Better than every method that does not look at the mesh at all, which
       is the floor a topology-respecting method has to clear. */
    for (char const *blind : {"linear", "roundrobin", "random"}) {
      INFO(blind);
      CHECK(grown.cut_faces < measure(blind, nparts).cut_faces);
    }

    CHECK(grown.cut_faces * 3 <= box.cut_faces * 4);
    CHECK(grown.max_neighbors <= box.max_neighbors);
  }

  /* Exactly the grid's own answer wherever the recursive halving lines up
     with the mesh: two, three and eight parts of an 8x6x4 brick. */
  for (int nparts : {2, 3, 8}) {
    INFO("nparts=" << nparts);
    Part::Metrics const grown = measure("bfs", nparts);
    Part::Metrics const box = measure("block", nparts);
    CHECK(grown.cut_faces == box.cut_faces);
    CHECK(grown.kinds[Part::POINT].duplicated ==
        box.kinds[Part::POINT].duplicated);
  }
}

TEST_CASE(
    "partition: refinement pays for the growth's mistakes", "[partition]") {
  /* Summed over part counts, not pointwise: refining a cut hands the
     recursion different halves, so a single count can get worse. */
  //! The two costs the refinement is aimed at, and the one it minimizes
  /*! Kernighan--Lin minimizes `cut_faces`; `duplicated` is the traffic that
      stands in for, so both are checked. */
  struct Field {
    char const *name;
    long (*of)(Part::Metrics const &);
  };
  static constexpr Field FIELDS[] = {
      {"cut faces", [](Part::Metrics const &m) { return m.cut_faces; }},
      {"duplicated points", [](Part::Metrics const &m) {
         return m.kinds[Part::POINT].duplicated;
       }}};

  Part::Options opt;
  auto sum = [&](Mesh &mesh, char const *method, Field const &f) {
    long total = 0;
    for (int nparts : {2, 3, 4, 8, 16}) {
      opt.nparts = nparts;
      Part::Zone_Map z2r;
      Part::make(method)->assign(mesh, opt, z2r);
      total += f.of(Part::measure(
          mesh, Part::build_decomposition(mesh, std::move(z2r), nparts)));
    }
    return total;
  };

  Brick::Spec spec;
  spec.nx = 8;
  spec.ny = 6;
  spec.nz = 4;

  SECTION("on a brick the grid already suits") {
    /* Little to win back here; this catches a refinement that starts costing
       something on the easy mesh. */
    Mesh mesh;
    brick(spec, mesh);
    for (Field const &f : FIELDS) {
      INFO(f.name);
      CHECK(sum(mesh, "bfs-kl", f) < sum(mesh, "bfs", f));
    }
  }

  SECTION("on a brick whose weights and shape disagree") {
    /* The tet layout is a draw from `Spec::seed` and the margins are one
       heuristic's outcome on it, so only the direction is asserted. */
    spec.tet_fraction = 0.4;
    Mesh mesh;
    brick(spec, mesh);
    for (Field const &f : FIELDS) {
      INFO(f.name);
      CHECK(sum(mesh, "bfs-kl", f) < sum(mesh, "bfs", f));
    }
    /* Whether refinement overtakes the grid depends on the tet draw, so it is
       not asserted. */
    Field const &dup = FIELDS[1];
    CHECK(sum(mesh, "bfs", dup) > sum(mesh, "block", dup));
  }
}

/* ----------------------------------- METIS -------------------------------- */

namespace {

//! Was this build configured with METIS?
bool have_metis() {
  Part::Method const *const m = Part::find_method("metis-kway-cut");
  return m != nullptr && m->available;
}

//! What one method costs on one mesh at one part count
Part::Metrics cost(
    Mesh &mesh, std::string const &method, int nparts, Part::Options opt = {}) {
  opt.nparts = nparts;
  Part::Zone_Map z2r;
  Part::make(method)->assign(mesh, opt, z2r);
  return Part::measure(
      mesh, Part::build_decomposition(mesh, std::move(z2r), nparts));
}

//! An 8x6x4 brick, all hexes unless `tets` says otherwise
Brick::Spec big_spec(double tets = 0.0) {
  Brick::Spec spec;
  spec.nx = 8;
  spec.ny = 6;
  spec.nz = 4;
  spec.tet_fraction = tets;
  return spec;
}

} // namespace

TEST_CASE("metis: a box mesh comes back cut the way the grid cuts it",
    "[partition]") {
  /* This tests the marshalling: a wrong row start, swapped weights or an
     `int` array passed to a 64-bit `idx_t` build gives METIS a different
     graph rather than an error, and lands far from the known optimum, the
     grid `block` produces.  METIS is a heuristic: over 60 seeds a correct
     graph stays within 1.6 times the grid and a scrambled one never comes
     within 2.7.  `metis-kway-vol` does not minimize the cut, so it is left
     out. */
  if (!have_metis())
    SKIP("this build was configured without METIS");

  Mesh mesh;
  brick(big_spec(), mesh);

  for (int nparts : {2, 4, 8, 16}) {
    INFO("nparts=" << nparts);
    Part::Metrics const box = cost(mesh, "block", nparts);
    for (char const *method : {"metis-kway-cut", "metis-rb"}) {
      INFO(method);
      Part::Metrics const m = cost(mesh, method, nparts);
      CHECK(m.cut_faces <= 2 * box.cut_faces);
      CHECK(m.kinds[Part::POINT].duplicated <=
          2 * box.kinds[Part::POINT].duplicated);
    }
  }
}

TEST_CASE("metis: a mesh whose weights and shape disagree is where it wins",
    "[partition]") {
  /* With tets the zones stop weighing the same, and balancing the weight
     pulls the cut off the geometric plane.  METIS does not win at every part
     count, so the sweep is summed. */
  if (!have_metis())
    SKIP("this build was configured without METIS");

  Mesh mesh;
  brick(big_spec(0.5), mesh);
  static constexpr int COUNTS[] = {2, 3, 4, 8, 16};

  auto total_cut = [&](std::string const &method) {
    long sum = 0;
    for (int nparts : COUNTS)
      sum += cost(mesh, method, nparts).cut_faces;
    return sum;
  };

  long const metis = total_cut("metis-kway-cut");
  for (std::string const &name : Part::methods()) {
    if (library_backed(name))
      continue;
    INFO(name);
    CHECK(metis < total_cut(name));
  }
}

TEST_CASE(
    "metis: the objective it is asked for changes its answer", "[partition]") {
  /* An `METIS_OPTION_OBJTYPE` that never reached METIS would make
     `metis-kway-cut` and `metis-kway-vol` give identical answers. */
  if (!have_metis())
    SKIP("this build was configured without METIS");

  Mesh mesh;
  brick(big_spec(), mesh);
  Part::Options opt;
  auto assign = [&](char const *method) {
    Part::Zone_Map z2r;
    Part::make(method)->assign(mesh, opt, z2r);
    return z2r;
  };
  /* Which answer is better is METIS's business, and at two parts the two
     objectives can share an optimum. */
  bool differ{false};
  for (int nparts : {2, 3, 4}) {
    opt.nparts = nparts;
    differ = differ || assign("metis-kway-cut") != assign("metis-kway-vol");
  }
  CHECK(differ);
}

TEST_CASE("partition: nparts must be positive", "[partition]") {
  Mesh mesh;
  brick(mixed_spec(), mesh);
  Part::Options opt;
  Part::Zone_Map z2r;
  for (int bad : {0, -1}) {
    opt.nparts = bad;
    CHECK_THROWS_AS(
        Part::make("linear")->assign(mesh, opt, z2r), std::invalid_argument);
  }
}

/* ------------------------------- the CSR --------------------------------- */

TEST_CASE("csr: items are grouped by key in item order", "[partition]") {
  /* Every table a decomposition rests on -- which ranks hold a point, which
     sides are on a face -- is built by this one counting sort, and the local
     index order rests on its rows coming out in item order. */
  std::vector<int> const key{2, 0, 5, 2, -1, 0, 2, 9};
  CSR const csr = build_csr(3, static_cast<int>(key.size()),
      [&key](int const i) { return key[static_cast<std::size_t>(i)]; });

  REQUIRE(csr.nrows() == 3);
  REQUIRE(csr.start == std::vector<int>{0, 2, 2, 5});
  REQUIRE(csr.value == std::vector<int>{1, 5, 0, 3, 6});
  CHECK(std::ranges::equal(csr[0], std::vector<int>{1, 5}));
  CHECK(csr[1].empty());
  CHECK(std::ranges::equal(csr[2], std::vector<int>{0, 3, 6}));

  SECTION("a keep predicate and a value function are honoured") {
    CSR const odd = build_csr(
        3, static_cast<int>(key.size()),
        [&key](int const i) { return key[static_cast<std::size_t>(i)]; },
        [](int const i) { return i % 2 == 1; },
        [](int const i) { return 10 * i; });
    REQUIRE(odd.start == std::vector<int>{0, 2, 2, 3});
    REQUIRE(odd.value == std::vector<int>{10, 50, 30});
  }

  SECTION("an empty table is still well formed") {
    CSR const none = build_csr(0, 0, [](int) { return 0; });
    REQUIRE(none.nrows() == 0);
    REQUIRE(none.start == std::vector<int>{0});
    REQUIRE(none.value.empty());
  }
}

/* --------------------------- the decomposition ---------------------------- */

namespace {

//! The decompositions the layout sweep runs over
struct Case {
  Brick::Spec spec;
  std::string method;
  int nparts;
  std::string describe() const {
    std::ostringstream os;
    os << spec.nx << 'x' << spec.ny << 'x' << spec.nz
       << " tets=" << spec.tet_fraction << ' ' << method
       << " nparts=" << nparts;
    return os.str();
  }
};

std::vector<Case> const &cases() {
  static std::vector<Case> const v = [] {
    std::vector<Case> c;
    for (auto const &spec : {[] {
                               Brick::Spec s;
                               s.nx = 4;
                               s.ny = 3;
                               s.nz = 2;
                               return s;
                             }(),
             [] {
               Brick::Spec s;
               s.nx = 3;
               s.ny = 3;
               s.nz = 2;
               s.tet_fraction = 0.5;
               return s;
             }(),
             [] {
               Brick::Spec s;
               s.nx = 3;
               s.ny = 2;
               s.nz = 2;
               s.tet_fraction = 1.0;
               s.boundary = Brick::Boundary_Style::PHANTOM_SIDES_ONLY;
               return s;
             }()})
      for (std::string const &method : Part::methods())
        for (int n : {1, 2, 3, 4, 7, 8})
          c.push_back({spec, method, n});
    return c;
  }();
  return v;
}

Part::Decomposition decompose(
    Mesh &mesh, Case const &c, Part::Decompose_Options const &dopt = {}) {
  brick(c.spec, mesh);
  Part::Options opt;
  opt.nparts = c.nparts;
  Part::Zone_Map z2r;
  Part::make(c.method)->assign(mesh, opt, z2r);
  return Part::build_decomposition(mesh, std::move(z2r), c.nparts, dopt);
}

//! Check that one rank's list is strictly ascending
bool ascending(std::vector<int> const &v, int lo, int hi) {
  return std::is_sorted(v.begin() + lo, v.begin() + hi) &&
      std::adjacent_find(v.begin() + lo, v.begin() + hi) == v.begin() + hi;
}

} // namespace

TEST_CASE("decompose: the layouts cover the mesh exactly once", "[partition]") {
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);

    struct Kind {
      char const *name;
      Part::Entity_Layout const *layout;
      SOA_Idx::Entity const *entity;
      bool exclusive; //!< strictly partitioned rather than duplicated on cuts
    };
    Kind const kinds[] = {{"point", &d.points, &mesh.points, false},
        {"edge", &d.edges, &mesh.edges, false},
        {"face", &d.faces, &mesh.faces, false},
        {"zone", &d.zones, &mesh.zones, true},
        {"corner", &d.corners, &mesh.corners, true},
        {"side", &d.sides, &mesh.sides, true},
        {"iota", &d.iotas, &mesh.iotas, true}};

    for (Kind const &k : kinds) {
      INFO(k.name);
      REQUIRE(k.layout->nparts() == c.nparts);
      REQUIRE(k.layout->nglobal() == k.entity->size());

      std::vector<int> copies(static_cast<std::size_t>(k.entity->size()), 0);
      for (int r = 0; r < c.nparts; ++r) {
        int const lo = k.layout->start[static_cast<std::size_t>(r)];
        int const hi = k.layout->start[static_cast<std::size_t>(r) + 1];
        CHECK(ascending(k.layout->gid, lo, hi));
        for (int i = lo; i < hi; ++i)
          copies[static_cast<std::size_t>(
              k.layout->gid[static_cast<std::size_t>(i)])] += 1;
      }

      for (int g = 0; g < k.entity->size(); ++g) {
        /* Every entity of the serial mesh is somewhere, exactly once if it is
           strictly partitioned, and the SOURCE is one of the ranks it is
           on. */
        int const n = copies[static_cast<std::size_t>(g)];
        CHECK(n >= 1);
        if (k.exclusive)
          CHECK(n == 1);
        int const owner = k.layout->owner[static_cast<std::size_t>(g)];
        REQUIRE(owner >= 0);
        REQUIRE(owner < c.nparts);
        CHECK(k.layout->local_index(owner, g) < k.layout->local_size(owner));
        CHECK(k.layout->local_index(owner, g) >= 0);
      }
    }
  }
}

TEST_CASE("decompose: one part reproduces the input numbering", "[partition]") {
  for (Case const &c : cases()) {
    if (c.nparts != 1)
      continue;
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    for (Part::Entity_Layout const *l : d.layouts()) {
      REQUIRE(l->ghost_local_size(0) == 0);
      REQUIRE(l->local_size(0) == l->nglobal());
      for (int g = 0; g < l->nglobal(); ++g) {
        REQUIRE(l->local_index(0, g) == g);
        REQUIRE(l->owner[static_cast<std::size_t>(g)] == 0);
      }
    }
  }
}

TEST_CASE("decompose: local and ghost indices round trip", "[partition]") {
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    for (Part::Entity_Layout const *l : d.layouts())
      for (int r = 0; r < c.nparts; ++r) {
        int const glo = l->gstart[static_cast<std::size_t>(r)];
        int const ghi = l->gstart[static_cast<std::size_t>(r) + 1];
        CHECK(ascending(l->ggid, glo, ghi));
        for (int i = 0; i < l->size(r); ++i)
          REQUIRE(l->local_index(r, l->global_index(r, i)) == i);

        /* Nothing is both local and a ghost here.  A shared point that this
           rank holds but does not source is *not* a ghost -- it is a COPY in
           the real index range -- so the two lists have to be compared
           directly rather than through `owner`. */
        std::vector<int> both;
        std::ranges::set_intersection(
            std::span{l->gid}.subspan(
                static_cast<std::size_t>(l->start[static_cast<std::size_t>(r)]),
                static_cast<std::size_t>(l->local_size(r))),
            std::span{l->ggid}.subspan(static_cast<std::size_t>(glo),
                static_cast<std::size_t>(ghi - glo)),
            std::back_inserter(both));
        CHECK(both.empty());
      }
  }
}

TEST_CASE("decompose: the holders tables invert the layouts", "[partition]") {
  /* `extract` and `measure` read `holders` and `ghost_holders` rather than
     the rank-keyed lists, so the two views have to say the same thing: rank
     r is in `holders[g]` exactly when g is in r's local range, and the ranks
     come out ascending, which is the order the neighbor lists are built in. */
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    for (int k = 0; k < Part::NKINDS; ++k) {
      INFO(Part::kind_name(k));
      Part::Entity_Layout const &l = *d.layouts()[static_cast<std::size_t>(k)];
      REQUIRE(l.holders.nrows() == l.nglobal());
      REQUIRE(l.ghost_holders.nrows() == l.nglobal());
      REQUIRE(l.holders.value.size() == l.gid.size());
      REQUIRE(l.ghost_holders.value.size() == l.ggid.size());

      for (int g = 0; g < l.nglobal(); ++g) {
        std::vector<int> local, ghost;
        for (int r = 0; r < c.nparts; ++r) {
          int const i = l.local_index(r, g);
          if (i < 0)
            continue;
          (i < l.local_size(r) ? local : ghost).push_back(r);
        }
        REQUIRE(std::ranges::equal(l.holders[g], local));
        REQUIRE(std::ranges::equal(l.ghost_holders[g], ghost));
      }
    }
  }
}

TEST_CASE("decompose: ghosts name only entities the rank already holds",
    "[partition]") {
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    auto const &s2zm = mesh.ds->caccess_intv("m:s>z");
    auto const s2f = Ume::host_index_map(*mesh.ds, "m:s>f");
    auto const &s2e = mesh.ds->caccess_intv("m:s>e");
    auto const &s2p1 = mesh.ds->caccess_intv("m:s>p1");
    auto const &s2p2 = mesh.ds->caccess_intv("m:s>p2");
    auto const &s2c1 = mesh.ds->caccess_intv("m:s>c1");
    auto const &s2c2 = mesh.ds->caccess_intv("m:s>c2");
    auto const &s2s3 = mesh.ds->caccess_intv("m:s>s3");
    auto const &s2s4 = mesh.ds->caccess_intv("m:s>s4");
    auto const s2s2 = Ume::host_index_map(*mesh.ds, "m:s>s2");
    auto const c2z = Ume::host_index_map(*mesh.ds, "m:c>z");
    auto const c2p = Ume::host_index_map(*mesh.ds, "m:c>p");

    for (int r = 0; r < c.nparts; ++r) {
      auto here = [r](Part::Entity_Layout const &l, int g) {
        return l.local_index(r, g) >= 0;
      };

      for (int i = d.zones.gstart[static_cast<std::size_t>(r)];
          i < d.zones.gstart[static_cast<std::size_t>(r) + 1]; ++i) {
        int const z = d.zones.ggid[static_cast<std::size_t>(i)];
        /* A ghost is a real zone that lives somewhere else. */
        CHECK(mesh.zones.mask[z] >= 1);
        CHECK(d.zones.owner[static_cast<std::size_t>(z)] != r);
      }

      for (int i = d.sides.gstart[static_cast<std::size_t>(r)];
          i < d.sides.gstart[static_cast<std::size_t>(r) + 1]; ++i) {
        int const s = d.sides.ggid[static_cast<std::size_t>(i)];
        INFO("rank " << r << " ghost side " << s);
        CHECK(here(d.zones, s2zm[static_cast<std::size_t>(s)]));
        /* Everything an imported side names has to be here already: there are
           no ghost points, edges or faces to fall back on. */
        CHECK(here(d.faces, s2f[static_cast<std::size_t>(s)]));
        CHECK(here(d.edges, s2e[static_cast<std::size_t>(s)]));
        CHECK(here(d.points, s2p1[static_cast<std::size_t>(s)]));
        CHECK(here(d.points, s2p2[static_cast<std::size_t>(s)]));
        CHECK(here(d.corners, s2c1[static_cast<std::size_t>(s)]));
        CHECK(here(d.corners, s2c2[static_cast<std::size_t>(s)]));
        /* `m:s>s2` and the `s3`/`s4` ring have to resolve; only `m:s>s5`,
           which leaves the face, is allowed to dangle. */
        CHECK(here(d.sides, s2s2[static_cast<std::size_t>(s)]));
        CHECK(here(d.sides, s2s3[static_cast<std::size_t>(s)]));
        CHECK(here(d.sides, s2s4[static_cast<std::size_t>(s)]));
      }

      for (int i = d.corners.gstart[static_cast<std::size_t>(r)];
          i < d.corners.gstart[static_cast<std::size_t>(r) + 1]; ++i) {
        int const cc = d.corners.ggid[static_cast<std::size_t>(i)];
        CHECK(here(d.zones, c2z[static_cast<std::size_t>(cc)]));
        CHECK(d.zones.owner[static_cast<std::size_t>(
                  c2z[static_cast<std::size_t>(cc)])] != r);
        CHECK(here(d.points, c2p[static_cast<std::size_t>(cc)]));
      }
    }
  }
}

namespace {

//! The number of (face, edge) facets that do not have both their sides
/*! The audit invariant a cut face is most likely to break.  It is decided by
    which sides get imported, so it can be checked from the layouts alone. */
long lonely_facets(Mesh const &mesh, Part::Decomposition const &d) {
  auto const s2f = Ume::host_index_map(*mesh.ds, "m:s>f");
  auto const &s2e = mesh.ds->caccess_intv("m:s>e");
  long lonely = 0;
  for (int r = 0; r < d.nparts; ++r) {
    std::vector<std::pair<int, int>> fe;
    for (int i = 0; i < d.sides.size(r); ++i) {
      int const s = d.sides.global_index(r, i);
      fe.emplace_back(
          s2f[static_cast<std::size_t>(s)], s2e[static_cast<std::size_t>(s)]);
    }
    std::ranges::sort(fe);
    for (std::size_t i = 0; i < fe.size();) {
      std::size_t j = i;
      while (j < fe.size() && fe[j] == fe[i])
        ++j;
      if (j - i != 2)
        lonely += 1;
      i = j;
    }
  }
  return lonely;
}

//! Check that rank `r`'s `m:s>s3`/`m:s>s4` name their serial partners
/*! A rank holds a (zone, face) ring whole or not at all, so both partners
    are always there: a missing one must fail, not match -1 with -1. */
void check_rings(
    Mesh const &mesh, Part::Decomposition const &d, int r, Mesh const &part) {
  for (char const *name : {"m:s>s3", "m:s>s4"}) {
    INFO(name);
    auto const &src = mesh.ds->caccess_intv(name);
    auto const &dst = part.ds->caccess_intv(name);
    for (int s = 0; s < part.sides.size(); ++s) {
      int const partner = d.sides.local_index(
          r, src[static_cast<std::size_t>(d.sides.global_index(r, s))]);
      CHECK(partner >= 0);
      CHECK(dst[static_cast<std::size_t>(s)] == partner);
    }
  }
}

} // namespace

TEST_CASE("decompose: every (face, edge) keeps both its sides", "[partition]") {
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    CHECK(lonely_facets(mesh, d) == 0);
  }
}

TEST_CASE("decompose: without ghosts a cut face loses a side", "[partition]") {
  /* Ghost_Depth::NONE, a diagnostic, breaks the invariant above the moment a
     face is cut. */
  Case c{mixed_spec(), "slab-x", 3};
  Mesh mesh;
  Part::Decompose_Options dopt;
  dopt.ghosts = Part::Ghost_Depth::NONE;
  Part::Decomposition const d = decompose(mesh, c, dopt);
  for (Part::Entity_Layout const *l : d.layouts())
    for (int r = 0; r < c.nparts; ++r)
      CHECK(l->ghost_local_size(r) == 0);
  CHECK(lonely_facets(mesh, d) > 0);

  Mesh m2;
  Part::Decomposition const full = decompose(m2, c);
  long ghost_zones = 0, ghost_sides = 0, ghost_corners = 0;
  for (int r = 0; r < c.nparts; ++r) {
    ghost_zones += full.zones.ghost_local_size(r);
    ghost_sides += full.sides.ghost_local_size(r);
    ghost_corners += full.corners.ghost_local_size(r);
  }
  CHECK(ghost_zones > 0);
  CHECK(ghost_sides > 0);
  CHECK(ghost_corners > 0);
  CHECK(lonely_facets(m2, full) == 0);
}

TEST_CASE(
    "extract: without ghosts a cut side is its own m:s>s2", "[partition]") {
  /* calc_face_area reads side_type(s2) unchecked and counts a side only if
     s <= s2, so a side whose partner is on another rank must name itself. */
  Case c{mixed_spec(), "slab-x", 3};
  Mesh mesh;
  Part::Decompose_Options dopt;
  dopt.ghosts = Part::Ghost_Depth::NONE;
  Part::Decomposition const d = decompose(mesh, c, dopt);
  auto const src_s2s2 = Ume::host_index_map(*mesh.ds, "m:s>s2");
  Ume::DS_Types::DBLA_T serial_area("serial_area", mesh.faces.size());
  Ume::calc_face_area(mesh, serial_area);
  auto const h_serial_area = Ume::host_read(serial_area);

  int cut = 0;
  for (int r = 0; r < c.nparts; ++r) {
    INFO("rank " << r);
    Mesh part;
    Ume::attach_serial_transport(part);
    Part::extract(mesh, d, r, part);

    auto const s2s2 = Ume::host_index_map(*part.ds, "m:s>s2");
    int const sll = part.sides.size();
    for (int s = 0; s < sll; ++s) {
      int const gp =
          src_s2s2[static_cast<std::size_t>(d.sides.global_index(r, s))];
      int const lp = gp >= 0 ? d.sides.local_index(r, gp) : -1;
      int const p = s2s2[static_cast<std::size_t>(s)];
      CHECK((p >= 0 && p < sll));
      CHECK(p == (lp >= 0 ? lp : s));
      cut += lp < 0 ? 1 : 0;
    }
    check_rings(mesh, d, r, part);

    /* A COPY face gets its area from its SOURCE's rank, which is not here. */
    Ume::DS_Types::DBLA_T area("area", part.faces.size());
    Ume::calc_face_area(part, area);
    auto const first_wrong_area = [&] {
      auto const h_area = Ume::host_read(area);
      for (int f = 0; f < part.faces.size(); ++f)
        if (part.faces.comm_type[static_cast<std::size_t>(f)] !=
                SOA_Idx::Entity::COPY &&
            h_area(f) !=
                Catch::Approx(h_serial_area(d.faces.global_index(r, f))))
          return f;
      return -1;
    };
    CHECK(first_wrong_area() == -1);
    /* Positive control: one changed face is found, which also shows that
       some face was compared. */
    auto const compared = std::ranges::find_if(part.faces.comm_type,
        [](int const t) { return t != SOA_Idx::Entity::COPY; });
    REQUIRE(compared != part.faces.comm_type.end());
    int const f0 = static_cast<int>(compared - part.faces.comm_type.begin());
    Ume::host_write(area)(f0) += 1.0;
    CHECK(first_wrong_area() == f0);
  }
  CHECK(cut > 0);
}

TEST_CASE("decompose: boundary zones follow their real zone", "[partition]") {
  Case c{mixed_spec(), "slab-y", 3};
  Mesh mesh;
  Part::Decomposition const d = decompose(mesh, c);
  auto const &s2z = mesh.ds->caccess_intv("m:s>z");
  auto const s2s2 = Ume::host_index_map(*mesh.ds, "m:s>s2");
  auto const &smask = mesh.sides.mask;
  auto const &zmask = mesh.zones.mask;

  int checked = 0;
  for (int s = 0; s < mesh.sides.size(); ++s) {
    if (smask[s] >= 0)
      continue;
    int const z = s2z[static_cast<std::size_t>(s)];
    if (zmask[z] >= 0)
      continue; // phantom-sides-only: the side is in the real zone already
    int const real =
        s2z[static_cast<std::size_t>(s2s2[static_cast<std::size_t>(s)])];
    CHECK(d.zones.owner[static_cast<std::size_t>(z)] ==
        d.zones.owner[static_cast<std::size_t>(real)]);
    checked += 1;
  }
  CHECK(checked > 0);
}

TEST_CASE("decompose: the owner rules all pick a rank that holds the entity",
    "[partition]") {
  Case c{mixed_spec(), "slab-x", 4};
  for (auto rule : {Part::Owner_Rule::LOWEST_RANK,
           Part::Owner_Rule::LEAST_LOADED, Part::Owner_Rule::HASH}) {
    INFO("rule " << static_cast<int>(rule));
    Mesh mesh;
    Part::Decompose_Options dopt;
    dopt.owner_rule = rule;
    Part::Decomposition const d = decompose(mesh, c, dopt);
    for (Part::Entity_Layout const *l : d.layouts())
      for (int g = 0; g < l->nglobal(); ++g) {
        int const owner = l->owner[static_cast<std::size_t>(g)];
        REQUIRE(owner >= 0);
        CHECK(l->local_index(owner, g) >= 0);
        CHECK(l->local_index(owner, g) < l->local_size(owner));
      }
  }

  /* Shared points are what the rule is about, and the default piles them onto
     the low ranks -- which is the imbalance the alternatives exist to fix. */
  Mesh mesh;
  Part::Decompose_Options low, balanced;
  balanced.owner_rule = Part::Owner_Rule::LEAST_LOADED;
  Part::Decomposition const a = decompose(mesh, c, low);
  Mesh mesh2;
  Part::Decomposition const b = decompose(mesh2, c, balanced);

  auto sourced = [](Part::Entity_Layout const &l, int nparts) {
    std::vector<long> n(static_cast<std::size_t>(nparts), 0);
    for (int owner : l.owner)
      if (owner >= 0)
        n[static_cast<std::size_t>(owner)] += 1;
    return n;
  };
  auto const na = sourced(a.points, c.nparts);
  auto const nb = sourced(b.points, c.nparts);
  auto spread = [](std::vector<long> const &v) {
    return *std::ranges::max_element(v) - *std::ranges::min_element(v);
  };
  CHECK(spread(nb) <= spread(na));
}

TEST_CASE("decompose: rejects a zone map it cannot use", "[partition]") {
  Mesh mesh;
  brick(mixed_spec(), mesh);
  Part::Options opt;
  opt.nparts = 2;
  Part::Zone_Map z2r;
  Part::make("linear")->assign(mesh, opt, z2r);

  CHECK_THROWS_AS(
      Part::build_decomposition(mesh, z2r, 0), std::invalid_argument);
  CHECK_THROWS_AS(Part::build_decomposition(mesh, Part::Zone_Map{0, 1}, 2),
      std::invalid_argument);

  Part::Zone_Map bad = z2r;
  for (int z = 0; z < mesh.zones.size(); ++z)
    if (mesh.zones.mask[z] >= 1) {
      bad[static_cast<std::size_t>(z)] = 2;
      break;
    }
  CHECK_THROWS_AS(
      Part::build_decomposition(mesh, bad, 2), std::invalid_argument);
}

TEST_CASE(
    "decompose: rejects a mesh whose maps name what it lacks", "[partition]") {
  using Catch::Matchers::ContainsSubstring;
  using Catch::Matchers::MessageMatches;

  Mesh mesh;
  brick(mixed_spec(), mesh);
  Part::Options opt;
  opt.nparts = 2;
  Part::Zone_Map z2r;
  Part::make("linear")->assign(mesh, opt, z2r);

  SECTION("a side in a zone past the last") {
    mesh.ds->access_intv("m:s>z")[0] = mesh.zones.size();
    CHECK_THROWS_MATCHES(Part::build_decomposition(mesh, z2r, 2),
        std::invalid_argument, MessageMatches(ContainsSubstring("side 0")));
  }
  SECTION("a corner in no zone") {
    Ume::host_write(mesh.ds->access_inta("m:c>z"))(0) = -1;
    CHECK_THROWS_MATCHES(Part::build_decomposition(mesh, z2r, 2),
        std::invalid_argument, MessageMatches(ContainsSubstring("corner 0")));
  }
  SECTION("a side on a point past the last") {
    mesh.ds->access_intv("m:s>p2")[0] = mesh.points.size();
    CHECK_THROWS_MATCHES(Part::build_decomposition(mesh, z2r, 2),
        std::invalid_argument, MessageMatches(ContainsSubstring("point")));
  }
  SECTION("a side in a zone that has mask 0") {
    /* A boundary zone: no other zone takes its rank from it. */
    auto const z = std::ranges::find_if(
        mesh.zones.mask, [](short const m) { return m < 0; });
    REQUIRE(z != mesh.zones.mask.end());
    *z = 0;
    CHECK_THROWS_MATCHES(Part::build_decomposition(mesh, z2r, 2),
        std::invalid_argument, MessageMatches(ContainsSubstring("mask 0")));
  }
}

TEST_CASE("decompose: rejects a rank of a partitioned mesh", "[partition]") {
  using Catch::Matchers::ContainsSubstring;
  using Catch::Matchers::MessageMatches;

  //! Rank 1 of three slabs at ghost depth `ghosts`, and a zone map for it
  auto rank_one = [](Part::Ghost_Depth const ghosts, Mesh &part,
                      Part::Zone_Map &z2r) {
    Case const c{mixed_spec(), "slab-x", 3};
    Mesh mesh;
    Part::Decompose_Options dopt;
    dopt.ghosts = ghosts;
    Part::Decomposition const d = decompose(mesh, c, dopt);
    Ume::attach_serial_transport(part);
    Part::extract(mesh, d, 1, part);
    Part::Options opt;
    opt.nparts = 2;
    Part::make("linear")->assign(part, opt, z2r);
  };

  SECTION("one with ghosts") {
    Mesh part;
    Part::Zone_Map z2r;
    rank_one(Part::Ghost_Depth::FACE_ADJACENT, part, z2r);
    REQUIRE(part.zones.ghost_local_size() > 0);
    CHECK_THROWS_MATCHES(Part::build_decomposition(part, z2r, 2),
        std::invalid_argument,
        MessageMatches(ContainsSubstring("it is rank 1 of 3")));
    part.numpe = 1;
    CHECK_THROWS_MATCHES(Part::build_decomposition(part, z2r, 2),
        std::invalid_argument,
        MessageMatches(ContainsSubstring("its zones [")));
  }
  SECTION("one without ghosts") {
    Mesh part;
    Part::Zone_Map z2r;
    rank_one(Part::Ghost_Depth::NONE, part, z2r);
    for (SOA_Idx::Entity const *e : Part::entities(part))
      REQUIRE(e->ghost_local_size() == 0);
    CHECK_THROWS_MATCHES(Part::build_decomposition(part, z2r, 2),
        std::invalid_argument,
        MessageMatches(ContainsSubstring("it is rank 1 of 3")));

    /* The exchange lists alone, then the rank count alone. */
    part.mype = 0;
    part.numpe = 1;
    REQUIRE_FALSE(part.points.myCpys.empty());
    CHECK_THROWS_MATCHES(Part::build_decomposition(part, z2r, 2),
        std::invalid_argument,
        MessageMatches(ContainsSubstring("exchange lists")));
    part.mype = 1;
    part.numpe = 3;
    for (SOA_Idx::Entity *e : std::initializer_list<SOA_Idx::Entity *>{
             &part.points, &part.edges, &part.faces, &part.zones, &part.corners,
             &part.sides, &part.iotas}) {
      e->myCpys.clear();
      e->mySrcs.clear();
    }
    CHECK_THROWS_MATCHES(Part::build_decomposition(part, z2r, 2),
        std::invalid_argument,
        MessageMatches(ContainsSubstring("it is rank 1 of 3")));

    /* Positive control: with neither, it is a serial mesh. */
    part.mype = 0;
    part.numpe = 1;
    CHECK_NOTHROW(Part::build_decomposition(part, z2r, 2));
  }
  SECTION("the only rank, which is indistinguishable from a serial mesh") {
    Case const c{mixed_spec(), "slab-x", 1};
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    Mesh part;
    Ume::attach_serial_transport(part);
    Part::extract(mesh, d, 0, part);
    CHECK(part.numpe == 1);
    Part::Options opt;
    opt.nparts = 2;
    Part::Zone_Map z2r;
    Part::make("linear")->assign(part, opt, z2r);
    CHECK_NOTHROW(Part::build_decomposition(part, z2r, 2));
  }
}

TEST_CASE("partition: scarce zones fill the low parts", "[partition]") {
  /* More parts than zones must give the first n parts one zone each; the
     weight rule alone would put a lone zone at part k/2. */
  Brick::Spec spec;
  spec.nx = spec.ny = spec.nz = 1;
  Mesh mesh;
  brick(spec, mesh);
  int const zones = static_cast<int>(Part::real_zones(mesh).size());
  REQUIRE(zones == 1);

  Part::Options opt;
  Part::Zone_Map z2r;
  for (std::string const &name : Part::methods())
    for (int nparts : {1, 2, 3, 8}) {
      INFO(name << " nparts=" << nparts);
      opt.nparts = nparts;
      Part::make(name)->assign(mesh, opt, z2r);
      for (int z = 0; z < mesh.zones.size(); ++z)
        if (mesh.zones.mask[z] >= 1)
          CHECK(z2r[static_cast<std::size_t>(z)] == 0);
    }
}
/* ------------------------------- extraction ------------------------------- */

TEST_CASE("extract: one part reproduces the input mesh", "[partition]") {
  /* With the `(is_ghost, global index)` ordering rule the one-rank map is the
     identity, so this compares every stored array against itself through the
     whole renumbering path. */
  for (Case const &c : cases()) {
    if (c.nparts != 1)
      continue;
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);

    Mesh part;
    Ume::attach_serial_transport(part);
    Part::extract(mesh, d, 0, part);

    CHECK(part.numpe == 1);
    CHECK(part.mype == 0);
    CHECK(part == mesh);
  }
}

TEST_CASE("extract: every partition passes the mesh audit", "[partition]") {
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    for (int r = 0; r < c.nparts; ++r) {
      INFO("rank " << r);
      Mesh part;
      Ume::attach_serial_transport(part);
      Part::extract(mesh, d, r, part);
      std::ostringstream report;
      bool const ok =
          SOA_Idx::audit(part, report, SOA_Idx::Audit_Options{}).ok();
      INFO(report.str());
      CHECK(ok);
      check_rings(mesh, d, r, part);
    }
  }
}

TEST_CASE("extract: degenerate part counts still produce valid meshes",
    "[partition]") {
  /* One cell and more parts than zones: an empty part must come out as a
     well-formed empty mesh. */
  Brick::Spec spec;
  spec.nx = spec.ny = spec.nz = 1;

  for (int nparts : {1, 2, 8}) {
    INFO("nparts " << nparts);
    Mesh mesh;
    brick(spec, mesh);
    Part::Options opt;
    opt.nparts = nparts;
    Part::Zone_Map z2r;
    Part::make("slab-x")->assign(mesh, opt, z2r);
    Part::Decomposition const d =
        Part::build_decomposition(mesh, std::move(z2r), nparts);

    int empty = 0;
    for (int r = 0; r < nparts; ++r) {
      INFO("rank " << r);
      Mesh part;
      Ume::attach_serial_transport(part);
      Part::extract(mesh, d, r, part);
      if (part.zones.size() == 0)
        empty += 1;
      std::ostringstream report;
      bool const ok =
          SOA_Idx::audit(part, report, SOA_Idx::Audit_Options{}).ok();
      INFO(report.str());
      CHECK(ok);
    }
    CHECK(empty == nparts - 1);
  }
}

/* --------------------------- the global-id side-car ----------------------- */

TEST_CASE("global ids: the side-car round trips", "[partition]") {
  /* A `.ume` file has nowhere to record global ids, so a run comparing itself
     against a serial one trusts this side-car completely. */
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    auto const layouts = d.layouts();

    for (int r = 0; r < c.nparts; ++r) {
      INFO("rank " << r);
      std::ostringstream out;
      Part::write_global_ids(d, r, out);
      std::istringstream in(out.str());
      Part::Global_Ids const g = Part::read_global_ids(in);

      CHECK(g.mype == r);
      CHECK(g.numpe == c.nparts);
      for (int k = 0; k < Part::NKINDS; ++k) {
        INFO(Part::kind_name(k));
        Part::Entity_Layout const &l = *layouts[static_cast<std::size_t>(k)];
        Part::Kind_Ids const &ids = g[k];
        REQUIRE(ids.local == l.local_size(r));
        REQUIRE(ids.ghost() == l.ghost_local_size(r));
        for (int i = 0; i < static_cast<int>(ids.gid.size()); ++i)
          REQUIRE(ids.gid[static_cast<std::size_t>(i)] == l.global_index(r, i));
      }
    }
  }
}

TEST_CASE("global ids: one part is the identity", "[partition]") {
  /* At one rank nothing is renumbered, so a reference run reads its own zone
     indices back unchanged. */
  Mesh mesh;
  Case const c{mixed_spec(), "linear", 1};
  Part::Decomposition const d = decompose(mesh, c);

  std::ostringstream out;
  Part::write_global_ids(d, 0, out);
  std::istringstream in(out.str());
  Part::Global_Ids const g = Part::read_global_ids(in);

  Part::Kind_Ids const &zones = g[Part::ZONE];
  REQUIRE(zones.local == mesh.zones.local_size());
  REQUIRE(zones.ghost() == 0);
  for (int z = 0; z < zones.local; ++z)
    REQUIRE(zones.gid[static_cast<std::size_t>(z)] == z);
}

TEST_CASE("global ids: a truncated side-car is rejected", "[partition]") {
  /* Reading the wrong file, or a partly written one, has to be an error
     rather than a short list of plausible indices: the comparison downstream
     would otherwise line the wrong zones up and disagree about physics. */
  Mesh mesh;
  Case const c{mixed_spec(), "slab-x", 3};
  Part::Decomposition const d = decompose(mesh, c);

  std::ostringstream out;
  Part::write_global_ids(d, 1, out);
  std::string const full = out.str();

  std::istringstream truncated(full.substr(0, full.size() / 2));
  CHECK_THROWS_AS(Part::read_global_ids(truncated), std::runtime_error);

  std::istringstream empty("");
  CHECK_THROWS_AS(Part::read_global_ids(empty), std::runtime_error);

  std::istringstream wrong("ume_gid 2\n");
  CHECK_THROWS_AS(Part::read_global_ids(wrong), std::runtime_error);
}

/* ---------------------------- cross-rank checks --------------------------- */

namespace {

//! Extract every rank of `d`.  A Mesh cannot be moved, so they are held by
//! pointer -- which is also the shape `check_partitions` wants them in.
std::vector<std::unique_ptr<Mesh>> extract_all(
    Mesh const &mesh, Part::Decomposition const &d) {
  std::vector<std::unique_ptr<Mesh>> parts;
  for (int r = 0; r < d.nparts; ++r) {
    parts.push_back(std::make_unique<Mesh>());
    Ume::attach_serial_transport(*parts.back());
    Part::extract(mesh, d, r, *parts.back());
  }
  return parts;
}

std::vector<Mesh const *> view(
    std::vector<std::unique_ptr<Mesh>> const &parts) {
  std::vector<Mesh const *> v;
  v.reserve(parts.size());
  for (auto const &p : parts)
    v.push_back(p.get());
  return v;
}

//! A three-way split of the mixed brick, for the tests that break one on
//! purpose
struct Split {
  Mesh mesh;
  Part::Decomposition d;
  std::vector<std::unique_ptr<Mesh>> parts;
  explicit Split(
      Part::Ghost_Depth const ghosts = Part::Ghost_Depth::FACE_ADJACENT) {
    Part::Decompose_Options dopt;
    dopt.ghosts = ghosts;
    d = decompose(mesh, Case{mixed_spec(), "slab-x", 3}, dopt);
    parts = extract_all(mesh, d);
  }
  //! Run the checks, leaving what they said in `last_report` for the caller
  Part::Check_Result check() const {
    std::ostringstream report;
    Part::Check_Result const res =
        Part::check_partitions(mesh, view(parts), report);
    last_report = report.str();
    return res;
  }
  //! The same for `check_decomposition`
  Part::Check_Result check_by_index() const {
    std::ostringstream report;
    Part::Check_Result const res =
        Part::check_decomposition(mesh, d, view(parts), report);
    last_report = report.str();
    return res;
  }
  mutable std::string last_report;
};

} // namespace

TEST_CASE("check: the ranks of a decomposition agree with each other",
    "[partition]") {
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    auto const parts = extract_all(mesh, d);

    std::ostringstream report;
    Part::Check_Result const res =
        Part::check_partitions(mesh, view(parts), report);
    Part::Check_Result const exact =
        Part::check_decomposition(mesh, d, view(parts), report);
    INFO(report.str());
    CHECK(res.ok());
    CHECK(res.problems == 0);
    CHECK(res.checks > 0);
    CHECK(exact.ok());
    CHECK(exact.checks > 0);
  }
}

TEST_CASE("decompose: an edge no side names goes where its endpoints are",
    "[partition]") {
  /* Two cells along x, one to a rank.  The points are numbered x-fastest, so
     0 is at x == 0, on rank 0 alone, and 2 and 11 are at x == 2, on rank 1
     alone. */
  Brick::Spec spec;
  spec.nx = 2;

  auto split = [&spec](
                   int const p1, int const p2, int const nparts, Mesh &mesh) {
    brick(spec, mesh);
    int const e = mesh.edges.size();
    mesh.edges.resize(e + 1, e + 1, 0);
    mesh.edges.mask[static_cast<std::size_t>(e)] = 1;
    mesh.edges.comm_type[static_cast<std::size_t>(e)] =
        SOA_Idx::Entity::INTERNAL;
    mesh.ds->access_intv("m:e>p1")[static_cast<std::size_t>(e)] = p1;
    mesh.ds->access_intv("m:e>p2")[static_cast<std::size_t>(e)] = p2;

    Part::Options opt;
    opt.nparts = nparts;
    Part::Zone_Map z2r;
    Part::make("slab-x")->assign(mesh, opt, z2r);
    return Part::build_decomposition(mesh, std::move(z2r), nparts);
  };

  SECTION("both on one rank, which is not rank 0") {
    for (int const nparts : {1, 2}) {
      INFO("nparts " << nparts);
      Mesh mesh;
      Part::Decomposition const d = split(2, 11, nparts, mesh);
      int const e = mesh.edges.size() - 1;
      REQUIRE(d.edges.holders[e].size() == 1);
      CHECK(d.edges.holders[e][0] == nparts - 1);
      CHECK(d.points.holders[2].size() == 1);

      auto const parts = extract_all(mesh, d);
      std::ostringstream report;
      CHECK(Part::check_partitions(mesh, view(parts), report).ok());
      for (auto const &part : parts)
        CHECK(SOA_Idx::audit(*part, report, SOA_Idx::Audit_Options{}).ok());
      INFO(report.str());
    }
  }

  SECTION("on no rank together") {
    Mesh mesh;
    Part::Decomposition const d = split(0, 11, 2, mesh);
    int const e = mesh.edges.size() - 1;
    REQUIRE(d.edges.holders[e].size() == 1);
    CHECK(d.edges.holders[e][0] == 0);
    CHECK(d.points.holders[11].size() == 2);

    auto const parts = extract_all(mesh, d);
    std::ostringstream report;
    CHECK(Part::check_partitions(mesh, view(parts), report).ok());
    INFO(report.str());
  }
}

TEST_CASE("audit: a shared boundary point is not held to part of its normal",
    "[partition]") {
  /* Dealing tets round robin leaves ranks holding a point of the brick's
     surface but none of the surface around it. */
  Brick::Spec spec;
  spec.nx = spec.ny = spec.nz = 3;
  spec.tet_fraction = 1.0;
  Mesh mesh;
  Part::Decomposition const d = decompose(mesh, Case{spec, "roundrobin", 7});

  int without_a_normal = 0;
  for (auto const &part : extract_all(mesh, d)) {
    std::ostringstream report;
    bool const ok =
        SOA_Idx::audit(*part, report, SOA_Idx::Audit_Options{}).ok();
    INFO(report.str());
    CHECK(ok);
    auto const norm = Ume::host_read(part->ds->caccess_vec3a("point_norm"));
    for (int p = 0; p < part->points.local_size(); ++p)
      if (part->points.mask[static_cast<std::size_t>(p)] < 0 &&
          !(vectormag(norm[static_cast<std::size_t>(p)]) > 0.5))
        without_a_normal += 1;
  }
  /* Or the audits above had nothing to skip. */
  CHECK(without_a_normal > 0);
}

TEST_CASE("audit: a live mask at or above local_size", "[partition]") {
  Mesh mesh;
  Part::Decomposition const d =
      decompose(mesh, Case{mixed_spec(), "slab-x", 3});
  auto const parts = extract_all(mesh, d);
  Mesh &part = *parts.front();
  int const first_ghost = part.zones.local_size();
  REQUIRE(first_ghost < part.zones.size());
  part.zones.mask[static_cast<std::size_t>(first_ghost)] = 1;

  SOA_Idx::Audit_Options mask_opts;
  mask_opts.topology = false;
  mask_opts.geometry = false;
  mask_opts.derived = false;
  std::ostringstream report;
  auto const res = SOA_Idx::audit(part, report, mask_opts);
  INFO(report.str());
  CHECK_FALSE(res.ok());
  CHECK_THAT(report.str(), Catch::Matchers::ContainsSubstring("but has mask"));
}

/* The reference datasets differ from Decompose's output in two ways: feeding
   a ghost does not make an entity a SOURCE there, and the shared points, edges
   and faces get copy records of their own alongside the ghosts'.  Rewriting a
   decomposition into that shape must not change the verdict. */
TEST_CASE("check: the reference meshes' copy bookkeeping is accepted",
    "[partition]") {
  Split split;
  REQUIRE(split.check().ok());

  int demoted{0}, recorded{0};
  for (auto const &p : split.parts) {
    /* A ghosted kind: the reference leaves the source of a ghost INTERNAL. */
    for (SOA_Idx::Entity *e : {static_cast<SOA_Idx::Entity *>(&p->sides),
             static_cast<SOA_Idx::Entity *>(&p->corners),
             static_cast<SOA_Idx::Entity *>(&p->zones)})
      for (std::size_t i = 0; i < e->comm_type.size(); ++i)
        if (e->comm_type[i] == SOA_Idx::Entity::SOURCE) {
          e->comm_type[i] = SOA_Idx::Entity::INTERNAL;
          demoted += 1;
        }

    /* A shared kind: the reference records every SOURCE, pointing at itself. */
    for (SOA_Idx::Entity *e : {static_cast<SOA_Idx::Entity *>(&p->points),
             static_cast<SOA_Idx::Entity *>(&p->edges),
             static_cast<SOA_Idx::Entity *>(&p->faces)})
      for (int i = 0; i < e->size(); ++i)
        if (e->comm_type[static_cast<std::size_t>(i)] ==
            SOA_Idx::Entity::SOURCE) {
          e->cpy_idx.push_back(i);
          e->src_pe.push_back(p->mype);
          e->src_idx.push_back(i);
          e->ghost_mask.push_back(1);
          recorded += 1;
        }
  }
  REQUIRE(demoted > 0);
  REQUIRE(recorded > 0);

  Part::Check_Result const res = split.check();
  INFO(split.last_report);
  CHECK(res.ok());
  CHECK(res.problems == 0);
}

TEST_CASE("check: a ghost whose source is somebody's copy is still caught",
    "[partition]") {
  /* The negative control for the relaxation above: INTERNAL is allowed on a
     ghost's source because it means "not shared", but COPY and GHOST still
     mean the source is not the authority for the value. */
  Split split;
  REQUIRE(split.check().ok());

  bool broke{false};
  for (auto const &p : split.parts) {
    SOA_Idx::Entity &e = p->zones;
    for (std::size_t i = 0; i < e.cpy_idx.size() && !broke; ++i) {
      int const pe = e.src_pe[i], si = e.src_idx[i];
      if (pe < 0 || pe >= static_cast<int>(split.parts.size()))
        continue;
      split.parts[static_cast<std::size_t>(pe)]
          ->zones.comm_type[static_cast<std::size_t>(si)] =
          SOA_Idx::Entity::COPY;
      broke = true;
    }
    if (broke)
      break;
  }
  REQUIRE(broke);

  Part::Check_Result const res = split.check();
  INFO(split.last_report);
  CHECK_FALSE(res.ok());
  CHECK_THAT(split.last_report,
      Catch::Matchers::ContainsSubstring("whose comm type is"));
}

TEST_CASE("check: the ranks alone are checkable without the serial mesh",
    "[partition]") {
  /* This is the form `ume_serial` gets: N files and nothing to compare them
     against but each other, so the reassembly checks do not run. */
  Case const c{mixed_spec(), "slab-y", 4};
  Mesh mesh;
  Part::Decomposition const d = decompose(mesh, c);
  auto const parts = extract_all(mesh, d);

  std::ostringstream with, without;
  Part::Check_Result const a = Part::check_partitions(mesh, view(parts), with);
  Part::Check_Result const b = Part::check_partitions(view(parts), without);
  INFO(with.str() << without.str());
  CHECK(a.ok());
  CHECK(b.ok());
  CHECK(b.checks < a.checks);
}

TEST_CASE("check: a permuted copy list is caught", "[partition]") {
  /* Swapping two entries of one copy list leaves each rank passing
     `mesh_audit` on its own, but every gather would put the values on the
     wrong points.  Nothing local can see it. */
  Split s;
  REQUIRE(s.check().ok());

  Ume::Comm::Neighbor *victim{nullptr};
  for (auto const &p : s.parts)
    for (auto &nbr : p->points.myCpys)
      if (victim == nullptr && nbr.elements.size() >= 2)
        victim = &nbr;
  REQUIRE(victim != nullptr);
  std::swap(victim->elements[0], victim->elements[1]);

  Part::Check_Result const res = s.check();
  INFO(s.last_report);
  CHECK(!res.ok());
  CHECK(res.failed_checks == 1);
  CHECK(res.problems >= 2);
}

TEST_CASE("check: a copy list that outgrows its source list is caught",
    "[partition]") {
  Split s;
  REQUIRE(s.check().ok());

  Ume::Comm::Neighbor *victim{nullptr};
  for (auto const &p : s.parts)
    for (auto &nbr : p->points.mySrcs)
      if (victim == nullptr && !nbr.elements.empty())
        victim = &nbr;
  REQUIRE(victim != nullptr);
  victim->elements.pop_back();

  Part::Check_Result const res = s.check();
  INFO(s.last_report);
  CHECK(!res.ok());
  CHECK(res.failed_checks == 1);
}

TEST_CASE(
    "check: a ghost pointed at the wrong source is caught", "[partition]") {
  Split s;
  REQUIRE(s.check().ok());

  bool moved{false};
  for (auto const &p : s.parts) {
    if (p->zones.ghost_local_size() == 0)
      continue;
    int const pe = p->zones.src_pe[0];
    int const n = s.parts[static_cast<std::size_t>(pe)]->zones.local_size();
    REQUIRE(n > 1);
    p->zones.src_idx[0] = (p->zones.src_idx[0] + 1) % n;
    moved = true;
    break;
  }
  REQUIRE(moved);

  Part::Check_Result const res = s.check();
  INFO(s.last_report);
  CHECK(!res.ok());
  CHECK(res.failed_checks == 1);
}

TEST_CASE("check: a zone no rank claims is caught", "[partition]") {
  /* Counting is not enough on its own, so both reassembly checks fire: one
     rank fewer zone in the total, and one zone of the serial mesh that
     nothing covers. */
  Split s;
  REQUIRE(s.check().ok());

  bool disowned{false};
  auto &zones = s.parts.front()->zones;
  for (int i = 0; i < zones.local_size(); ++i)
    if (zones.comm_type[static_cast<std::size_t>(i)] ==
        SOA_Idx::Entity::INTERNAL) {
      zones.comm_type[static_cast<std::size_t>(i)] = SOA_Idx::Entity::COPY;
      disowned = true;
      break;
    }
  REQUIRE(disowned);

  Part::Check_Result const res = s.check();
  INFO(s.last_report);
  CHECK(!res.ok());
  CHECK(res.failed_checks == 2);
}

TEST_CASE("check: two sides on one edge are told apart", "[partition]") {
  /* A side's two endpoints do not name it: the two sides of a zone that meet
     along an edge, one on each of the two faces sharing that edge, have the
     same pair.  Swapping such a pair in a copy list is the permutation that a
     coordinate comparison is most likely to wave through, so it is the one
     worth pinning down. */
  Split s;
  REQUIRE(s.check().ok());

  Ume::Comm::Neighbor *victim{nullptr};
  std::size_t a{0}, b{0};
  for (auto const &p : s.parts) {
    auto const &s2p1 = p->ds->caccess_intv("m:s>p1");
    auto const &s2p2 = p->ds->caccess_intv("m:s>p2");
    auto ends = [&](int i) {
      auto const u = static_cast<std::size_t>(i);
      return std::minmax(s2p1[u], s2p2[u]);
    };
    for (auto &nbr : p->sides.myCpys)
      for (std::size_t i = 0; i < nbr.elements.size() && victim == nullptr; ++i)
        for (std::size_t j = i + 1; j < nbr.elements.size(); ++j)
          if (ends(nbr.elements[i]) == ends(nbr.elements[j])) {
            victim = &nbr;
            a = i;
            b = j;
            break;
          }
    if (victim != nullptr)
      break;
  }
  REQUIRE(victim != nullptr);
  std::swap(victim->elements[a], victim->elements[b]);

  Part::Check_Result const res = s.check();
  INFO(s.last_report);
  CHECK(!res.ok());
  CHECK(res.failed_checks == 1);
}

namespace {

//! `part`'s ghost zones that touch it at one point, keyed by that point
/*! Under `POINT_ADJACENT` such a zone brings one corner, so its coordinates
    are that point's, which every zone around the point contains. */
std::map<int, std::vector<int>> one_point_ghost_zones(Mesh const &part) {
  auto const c2z = Ume::host_index_map(*part.ds, "m:c>z");
  auto const c2p = Ume::host_index_map(*part.ds, "m:c>p");
  std::map<int, std::vector<int>> points_of;
  for (int c = part.corners.local_size(); c < part.corners.size(); ++c)
    points_of[c2z[static_cast<std::size_t>(c)]].push_back(
        c2p[static_cast<std::size_t>(c)]);
  std::map<int, std::vector<int>> by_point;
  for (auto const &[z, points] : points_of)
    if (points.size() == 1)
      by_point[points.front()].push_back(z);
  return by_point;
}

//! Check that only `check_decomposition` sees what was done to `s`
void only_by_index(Split const &s, char const *const check_name) {
  for (auto const &part : s.parts) {
    std::ostringstream audit;
    bool const ok = SOA_Idx::audit(*part, audit, SOA_Idx::Audit_Options{}).ok();
    INFO(audit.str());
    CHECK(ok);
  }
  {
    Part::Check_Result const coords = s.check();
    INFO(s.last_report);
    CHECK(coords.ok());
  }
  Part::Check_Result const res = s.check_by_index();
  INFO(s.last_report);
  CHECK(res.failed_checks == 1);
  CHECK_THAT(s.last_report, Catch::Matchers::ContainsSubstring(check_name));
}

} // namespace

TEST_CASE(
    "check: every ghost depth is the serial mesh by index", "[partition]") {
  /* FACE_ADJACENT is swept by "the ranks of a decomposition agree with each
     other". */
  for (auto const ghosts :
      {Part::Ghost_Depth::NONE, Part::Ghost_Depth::POINT_ADJACENT})
    for (Case const &c : cases()) {
      INFO(c.describe() << ", ghost depth " << static_cast<int>(ghosts));
      Mesh mesh;
      Part::Decompose_Options dopt;
      dopt.ghosts = ghosts;
      Part::Decomposition const d = decompose(mesh, c, dopt);
      auto const parts = extract_all(mesh, d);
      std::ostringstream report;
      Part::Check_Result const res =
          Part::check_decomposition(mesh, d, view(parts), report);
      INFO(report.str());
      CHECK(res.ok());
      CHECK(res.checks == 7);
    }
}

namespace {

//! Take ghost `i` of rank `r` out of `l`, as a broken import rule would
void drop_ghost(Part::Entity_Layout &l, int const r, int const i) {
  auto const at = static_cast<std::size_t>(r);
  l.ggid.erase(l.ggid.begin() + l.gstart[at] + i);
  for (std::size_t q = at + 1; q < l.gstart.size(); ++q)
    l.gstart[q] -= 1;
  l.index_holders();
}

//! Put serial entity `g` among rank `r`'s ghosts in `l`
void add_ghost(Part::Entity_Layout &l, int const r, int const g) {
  auto const at = static_cast<std::size_t>(r);
  auto const lo = l.ggid.begin() + l.gstart[at];
  auto const hi = l.ggid.begin() + l.gstart[at + 1];
  l.ggid.insert(std::lower_bound(lo, hi, g), g);
  for (std::size_t q = at + 1; q < l.gstart.size(); ++q)
    l.gstart[q] += 1;
  l.index_holders();
}

//! Take ghost zone `i` of rank `r` out of `d`, with its sides and corners
void drop_ghost_zone(
    Part::Decomposition &d, Mesh const &mesh, int const r, int const i) {
  int const z = d.zones.global_index(r, d.zones.local_size(r) + i);
  /* Last first, so the indices still to visit hold. */
  for (auto const &[layout, name] :
      {std::pair{&d.sides, "m:s>z"}, std::pair{&d.corners, "m:c>z"}}) {
    auto const e2z = Ume::host_index_map(*mesh.ds, name);
    for (int j = layout->ghost_local_size(r) - 1; j >= 0; --j)
      if (e2z[static_cast<std::size_t>(
              layout->global_index(r, layout->local_size(r) + j))] == z)
        drop_ghost(*layout, r, j);
  }
  drop_ghost(d.zones, r, i);
}

} // namespace

TEST_CASE("check: a ghost ring with a side missing is caught", "[partition]") {
  /* Every map that named the side now has nothing to name.  extract writes
     the fallbacks, and only the import rule says they cannot occur here: its
     partner's s2 names itself although there are ghosts, its ring's s3 and
     s4 are -1, and its s5 partner, a ghost on a face the rank holds, has
     s5 -1. */
  Split s{Part::Ghost_Depth::POINT_ADJACENT};
  auto const &s2s5 = s.mesh.ds->caccess_intv("m:s>s5");
  int r{0}, victim{-1};
  for (; r < s.d.nparts && victim < 0; ++r) {
    int const nl = s.d.sides.local_size(r);
    for (int i = 0; i < s.d.sides.ghost_local_size(r) && victim < 0; ++i) {
      int const p5 =
          s2s5[static_cast<std::size_t>(s.d.sides.global_index(r, nl + i))];
      if (p5 >= 0 && s.d.sides.local_index(r, p5) >= nl)
        victim = i;
    }
  }
  REQUIRE(victim >= 0);
  drop_ghost(s.d.sides, r - 1, victim);
  s.parts = extract_all(s.mesh, s.d);

  std::ostringstream audit;
  CHECK_FALSE(SOA_Idx::audit(*s.parts[static_cast<std::size_t>(r - 1)], audit,
      SOA_Idx::Audit_Options{})
          .ok());
  {
    Part::Check_Result const coords = s.check();
    INFO(s.last_report);
    CHECK(coords.ok());
  }
  Part::Check_Result const res = s.check_by_index();
  INFO(s.last_report);
  CHECK(res.failed_checks == 2);
  for (char const *name : {"lacks ghost side", "has m:s>s2", "has m:s>s3",
           "has m:s>s4", "has m:s>s5"})
    CHECK_THAT(s.last_report, Catch::Matchers::ContainsSubstring(name));
}

TEST_CASE(
    "check: a ghost zone missing across a cut face is caught", "[partition]") {
  Split s;
  REQUIRE(s.d.zones.ghost_local_size(0) > 0);
  drop_ghost_zone(s.d, s.mesh, 0, 0);
  s.parts = extract_all(s.mesh, s.d);

  {
    Part::Check_Result const coords = s.check();
    INFO(s.last_report);
    CHECK(coords.ok());
  }
  Part::Check_Result const res = s.check_by_index();
  INFO(s.last_report);
  CHECK(res.failed_checks == 2);
  for (char const *name : {"lacks ghost zone", "has m:f>z"})
    CHECK_THAT(s.last_report, Catch::Matchers::ContainsSubstring(name));
}

TEST_CASE("check: a ghost zone missing at a point is caught", "[partition]") {
  /* A zone that touches the rank only at points brings corners and no side,
     and its corners go with it, so no stored map on the rank names it. */
  Split s{Part::Ghost_Depth::POINT_ADJACENT};
  auto const &s2z = s.mesh.ds->caccess_intv("m:s>z");
  int r{0}, victim{-1};
  for (; r < s.d.nparts && victim < 0; ++r) {
    std::set<int> with_sides;
    for (int j = 0; j < s.d.sides.ghost_local_size(r); ++j)
      with_sides.insert(s2z[static_cast<std::size_t>(
          s.d.sides.global_index(r, s.d.sides.local_size(r) + j))]);
    for (int i = 0; i < s.d.zones.ghost_local_size(r) && victim < 0; ++i)
      if (!with_sides.contains(
              s.d.zones.global_index(r, s.d.zones.local_size(r) + i)))
        victim = i;
  }
  REQUIRE(victim >= 0);
  drop_ghost_zone(s.d, s.mesh, r - 1, victim);
  s.parts = extract_all(s.mesh, s.d);
  only_by_index(s, "lacks ghost zone");
}

TEST_CASE("check: an extra ghost zone is caught", "[partition]") {
  /* A real zone that rank 0 neither owns nor ghosts, added alone: no corner
     or side comes with it. */
  Split s;
  int extra{-1};
  for (int z = 0; z < s.mesh.zones.size() && extra < 0; ++z)
    if (s.mesh.zones.mask[static_cast<std::size_t>(z)] >= 1 &&
        s.d.zones.local_index(0, z) < 0)
      extra = z;
  REQUIRE(extra >= 0);
  add_ghost(s.d.zones, 0, extra);
  s.parts = extract_all(s.mesh, s.d);
  only_by_index(s, "has ghost zone");
}

TEST_CASE("check: a ghost's map that only the serial mesh vouches for",
    "[partition]") {
  /* Each of these passes mesh_audit, which follows no ghost side's s3, s4,
     s5 or c1/c2 and allows a ghost corner's m:c>z to dangle, and the
     coordinate comparison, which cannot place an entity with an out-of-range
     map and so lets it pass. */
  Split s;
  Mesh &part = *s.parts.front();
  auto const side = static_cast<std::size_t>(part.sides.local_size());
  auto const corner = static_cast<std::size_t>(part.corners.local_size());
  REQUIRE(side < static_cast<std::size_t>(part.sides.size()));
  REQUIRE(corner < static_cast<std::size_t>(part.corners.size()));
  auto map = [&part](char const *name) -> auto & {
    return part.ds->access_intv(name);
  };
  int const nsides = part.sides.size();

  SECTION("m:s>s3 names the next side") {
    map("m:s>s3")[side] = (map("m:s>s3")[side] + 1) % nsides;
  }
  SECTION("m:s>s4 names the next side") {
    map("m:s>s4")[side] = (map("m:s>s4")[side] + 1) % nsides;
  }
  SECTION("m:s>s5 names a side where it has no partner, or none") {
    map("m:s>s5")[side] = map("m:s>s5")[side] < 0 ? 0 : -1;
  }
  SECTION("m:s>c1 names the next corner") {
    map("m:s>c1")[side] = (map("m:s>c1")[side] + 1) % part.corners.size();
  }
  SECTION("m:s>p1 is out of range") {
    map("m:s>p1")[side] = part.points.size();
  }
  SECTION("m:s>z is out of range") { map("m:s>z")[side] = part.zones.size(); }
  SECTION("m:c>z is out of range") {
    Ume::host_write(part.ds->access_inta("m:c>z"))(corner) = part.zones.size();
  }
  SECTION("m:f>z1/z2 names another ghost zone") {
    int const nl = part.zones.local_size(), n = part.zones.size();
    bool moved{false};
    for (char const *name : {"m:f>z1", "m:f>z2"})
      for (int &z : map(name))
        if (!moved && z >= nl) {
          z = nl + (z - nl + 1) % (n - nl);
          moved = true;
        }
    REQUIRE(moved);
  }

  only_by_index(s, "stored maps are the serial mesh's");
}

TEST_CASE("check: a ghost_mask that is not the serial mask is caught",
    "[partition]") {
  /* check_ghosts asks only whether it is zero, as the reference meshes
     allow. */
  Split s;
  auto &zones = s.parts.front()->zones;
  REQUIRE(!zones.ghost_mask.empty());
  REQUIRE(zones.ghost_mask[0] != 0);
  zones.ghost_mask[0] = -zones.ghost_mask[0];
  only_by_index(s, "ghost records name");
}

TEST_CASE("check: a point ghost sourced by another zone at its point is caught",
    "[partition]") {
  Split s{Part::Ghost_Depth::POINT_ADJACENT};
  bool moved{false};
  for (int r = 0; r < s.d.nparts && !moved; ++r) {
    Mesh &part = *s.parts[static_cast<std::size_t>(r)];
    for (auto const &[p, zs] : one_point_ghost_zones(part)) {
      auto const i =
          static_cast<std::size_t>(zs.front() - part.zones.local_size());
      int const pe = part.zones.src_pe[i];
      Mesh const &there = *s.parts[static_cast<std::size_t>(pe)];
      int const lp = s.d.points.local_index(pe, s.d.points.global_index(r, p));
      auto const c2p = Ume::host_index_map(*there.ds, "m:c>p");
      auto const c2z = Ume::host_index_map(*there.ds, "m:c>z");
      for (int c = 0; c < there.corners.local_size() && !moved; ++c) {
        int const z = c2z[static_cast<std::size_t>(c)];
        if (c2p[static_cast<std::size_t>(c)] == lp &&
            z != part.zones.src_idx[i] && z < there.zones.local_size()) {
          part.zones.src_idx[i] = z;
          moved = true;
        }
      }
      if (moved)
        break;
    }
  }
  REQUIRE(moved);
  only_by_index(s, "ghost records name");
}

TEST_CASE("check: two point ghosts swapped in a copy list are caught",
    "[partition]") {
  /* The permutation that check_pairing exists to catch, between two ghosts
     whose coordinates are the same one point. */
  Split s{Part::Ghost_Depth::POINT_ADJACENT};
  bool swapped{false};
  for (auto const &part : s.parts) {
    std::map<int, int> point_of;
    for (auto const &[p, zs] : one_point_ghost_zones(*part))
      for (int const z : zs)
        point_of[z] = p;
    for (auto &nbr : part->zones.myCpys) {
      std::map<int, std::size_t> seen; // point -> position in the list
      for (std::size_t j = 0; j < nbr.elements.size() && !swapped; ++j) {
        auto const it = point_of.find(nbr.elements[j]);
        if (it == point_of.end())
          continue;
        auto const [prev, fresh] = seen.emplace(it->second, j);
        if (!fresh) {
          std::swap(nbr.elements[prev->second], nbr.elements[j]);
          swapped = true;
        }
      }
    }
    if (swapped)
      break;
  }
  REQUIRE(swapped);
  only_by_index(s, "same serial entity");
}

TEST_CASE(
    "check: ranks of another decomposition are told apart", "[partition]") {
  Split s;
  Mesh other;
  Part::Decomposition const d =
      decompose(other, Case{mixed_spec(), "slab-y", 3});
  std::ostringstream report;
  Part::Check_Result const res =
      Part::check_decomposition(s.mesh, d, view(s.parts), report);
  INFO(report.str());
  CHECK(res.failed_checks == 1);
  CHECK(res.checks == 3);
  CHECK_THAT(report.str(),
      Catch::Matchers::ContainsSubstring("the ranks are the decomposition's"));
}

/* A rank read from a file can carry an array of any length.  Both checks report
   it and stop, rather than index it. */
TEST_CASE("check: an array of the wrong length is reported and not read",
    "[partition]") {
  Split s;
  REQUIRE(s.check().ok());
  REQUIRE(s.check_by_index().ok());

  std::string expected;
  SECTION("on a rank") {
    Mesh &rank = *s.parts[1];
    rank.ds->access_intv("m:s>z").resize(10);
    expected = "rank 1: m:s>z has 10 entries for " +
        std::to_string(rank.sides.size()) + " sides";
  }
  SECTION("on the serial mesh") {
    auto const map = Ume::host_index_map(*s.mesh.ds, "m:c>p");
    Ume::assign_index_map(
        *s.mesh.ds, "m:c>p", std::vector<int>(map.begin(), map.begin() + 10));
    expected = "the serial mesh: m:c>p has 10 entries for " +
        std::to_string(s.mesh.corners.size()) + " corners";
  }
  SECTION("a rank's comm_type") {
    Mesh &rank = *s.parts[1];
    rank.sides.comm_type.pop_back();
    expected = "rank 1: side comm_type has " +
        std::to_string(rank.sides.size() - 1) + " entries for " +
        std::to_string(rank.sides.size()) + " sides";
  }
  SECTION("a rank's copy records") {
    Mesh &rank = *s.parts[1];
    REQUIRE(!rank.zones.src_pe.empty());
    rank.zones.src_pe.pop_back();
    expected = "rank 1: zones: copy records disagree in length";
  }

  for (bool const by_index : {false, true}) {
    INFO((by_index ? "check_decomposition" : "check_partitions"));
    Part::Check_Result const res = by_index ? s.check_by_index() : s.check();
    INFO(s.last_report);
    CHECK_FALSE(res.ok());
    CHECK(res.checks == 1);
    CHECK(res.problems == 1);
    CHECK_THAT(s.last_report, Catch::Matchers::ContainsSubstring(expected));
  }
}

/* -------------------------------- metrics --------------------------------- */

namespace {

SOA_Idx::Entity const &entity_of(Mesh const &m, int const kind) {
  switch (kind) {
  case Part::POINT:
    return m.points;
  case Part::EDGE:
    return m.edges;
  case Part::FACE:
    return m.faces;
  case Part::ZONE:
    return m.zones;
  case Part::CORNER:
    return m.corners;
  case Part::SIDE:
    return m.sides;
  default:
    return m.iotas;
  }
}

long elements_in(Ume::Comm::Neighbors const &n) {
  long total = 0;
  for (auto const &nbr : n)
    total += static_cast<long>(nbr.elements.size());
  return total;
}

} // namespace

TEST_CASE("decompose: entities() lists the mesh in Kind order", "[partition]") {
  /* The switch above is the independent spelling of the order; the library's
     one accessor has to agree with it, kind for kind, because everything
     that pairs `Decomposition::layouts()` with a mesh goes through it. */
  Mesh mesh;
  for (int k = 0; k < Part::NKINDS; ++k) {
    INFO(Part::kind_name(k));
    CHECK(Part::entities(mesh)[static_cast<std::size_t>(k)] ==
        &entity_of(mesh, k));
  }
}

namespace {

//! z % nparts over the real zones: the worst zone map there is
Part::Zone_Map scattered(Mesh const &mesh, int nparts) {
  Part::Zone_Map z2r(static_cast<std::size_t>(mesh.zones.size()), -1);
  int next = 0;
  for (int z = 0; z < mesh.zones.size(); ++z)
    if (mesh.zones.mask[z] >= 1)
      z2r[static_cast<std::size_t>(z)] = next++ % nparts;
  return z2r;
}

} // namespace

TEST_CASE("metrics: one rank costs nothing", "[partition]") {
  for (Case const &c : cases()) {
    if (c.nparts != 1)
      continue;
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    Part::Metrics const m = Part::measure(mesh, d);

    REQUIRE(m.nparts == 1);
    for (int k = 0; k < Part::NKINDS; ++k) {
      INFO(Part::kind_name(k));
      auto const &km = m.kinds[static_cast<std::size_t>(k)];
      CHECK(km.local.front() == km.serial);
      CHECK(km.total_ghost == 0);
      CHECK(km.duplicated == 0);
      CHECK(km.src_elems.front() == 0);
      CHECK(km.cpy_elems.front() == 0);
      CHECK(km.max_neighbors == 0);
      CHECK(km.imbalance == (km.total_load > 0 ? 1.0 : 0.0));
    }
    CHECK(m.cut_faces == 0);
    CHECK(m.cut_face_points == 0);
    CHECK(m.interior_faces > 0);
    CHECK(m.max_neighbors == 0);
    CHECK(m.total_comm_elems() == 0);
    CHECK(m.max_surface_to_volume == 0.0);
  }
}

TEST_CASE("metrics: the numbers are what extract produces", "[partition]") {
  /* Measuring the `Decomposition` spares a sweep from building the meshes,
     which is worth something only if every counter matches them exactly. */
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    Part::Decomposition const d = decompose(mesh, c);
    Part::Metrics const m = Part::measure(mesh, d);
    auto const parts = extract_all(mesh, d);

    REQUIRE(m.nparts == d.nparts);
    std::vector<long> sends(
        static_cast<std::size_t>(d.nparts) * static_cast<std::size_t>(d.nparts),
        0);

    for (int pe = 0; pe < d.nparts; ++pe) {
      auto const u = static_cast<std::size_t>(pe);
      INFO("rank " << pe);
      std::set<int> all_nbrs;
      for (int k = 0; k < Part::NKINDS; ++k) {
        INFO(Part::kind_name(k));
        auto const &km = m.kinds[static_cast<std::size_t>(k)];
        SOA_Idx::Entity const &e = entity_of(*parts[u], k);

        CHECK(km.local[u] == e.local_size());
        CHECK(km.ghost[u] == e.ghost_local_size());
        CHECK(km.src_elems[u] == elements_in(e.mySrcs));
        CHECK(km.cpy_elems[u] == elements_in(e.myCpys));

        std::set<int> nbrs;
        for (auto const *n : {&e.mySrcs, &e.myCpys})
          for (auto const &nbr : *n) {
            nbrs.insert(nbr.pe);
            all_nbrs.insert(nbr.pe);
          }
        CHECK(km.neighbors[u] == static_cast<int>(nbrs.size()));

        for (auto const &nbr : e.mySrcs)
          sends[u * static_cast<std::size_t>(d.nparts) +
              static_cast<std::size_t>(nbr.pe)] +=
              static_cast<long>(nbr.elements.size());
      }
      CHECK(m.neighbors[u] == static_cast<int>(all_nbrs.size()));
    }
    CHECK(m.comm_matrix == sends);
  }
}

TEST_CASE(
    "metrics: a scattered zone map costs more than a slab", "[partition]") {
  /* The metrics must tell a good decomposition from the worst one. */
  constexpr int NPARTS = 4;
  Mesh mesh;
  brick(mixed_spec(), mesh);

  Part::Options opt;
  opt.nparts = NPARTS;
  Part::Zone_Map slab;
  Part::make("slab-x")->assign(mesh, opt, slab);

  Part::Metrics const good = Part::measure(
      mesh, Part::build_decomposition(mesh, std::move(slab), NPARTS));
  Part::Metrics const bad = Part::measure(
      mesh, Part::build_decomposition(mesh, scattered(mesh, NPARTS), NPARTS));

  CHECK(bad.kinds[Part::POINT].duplicated > good.kinds[Part::POINT].duplicated);
  CHECK(bad.cut_faces > good.cut_faces);
  CHECK(bad.total_comm_elems() > good.total_comm_elems());
  CHECK(bad.max_neighbors == NPARTS - 1);
  CHECK(bad.max_neighbors >= good.max_neighbors);
  CHECK(bad.mean_surface_to_volume >= good.mean_surface_to_volume);

  /* Load balance is the one thing round robin is good at, and the metric has
     to say so rather than condemning it across the board. */
  CHECK(bad.kinds[Part::ZONE].imbalance <= good.kinds[Part::ZONE].imbalance);
}

TEST_CASE("metrics: the CSV row matches its header", "[partition]") {
  /* A sweep concatenates rows from separately configured builds under one
     header, so a row that has drifted from the header is silently wrong data
     rather than a broken file. */
  Mesh mesh;
  Part::Decomposition const d =
      decompose(mesh, Case{mixed_spec(), "slab-y", 3});
  Part::Metrics const m = Part::measure(mesh, d);

  auto fields = [](std::string const &line) {
    return 1 + std::count(line.begin(), line.end(), ',');
  };

  std::ostringstream head, row;
  Part::report_csv_header(head);
  Part::report_csv(m, "slab-y", row);
  INFO(head.str() << row.str());

  std::string const h = head.str(), r = row.str();
  REQUIRE(h.back() == '\n');
  REQUIRE(r.back() == '\n');
  CHECK(std::count(h.begin(), h.end(), '\n') == 1);
  CHECK(std::count(r.begin(), r.end(), '\n') == 1);
  CHECK(fields(h) == fields(r));
  CHECK(r.starts_with("slab-y,3,"));

  /* And the matrix is nparts rows of nparts columns, whatever is in it. */
  std::ostringstream matrix;
  Part::write_comm_matrix(m, matrix);
  std::istringstream in(matrix.str());
  int rows = 0;
  for (std::string line; std::getline(in, line); ++rows)
    CHECK(fields(line) == d.nparts);
  CHECK(rows == d.nparts);
}

/* --------------------------------- KaHyPar -------------------------------- */

namespace {

//! Was this build configured with Mt-KaHyPar?
bool have_kahypar() {
  Part::Method const *const m = Part::find_method("kahypar");
  return m != nullptr && m->available;
}

//! The three presets, which differ in quality and in reproducibility
constexpr char const *KAHYPAR_METHODS[] = {
    "kahypar", "kahypar-quality", "kahypar-det"};

} // namespace

TEST_CASE(
    "partition: the nets count the traffic the metrics do", "[partition]") {
  /* Sum(lambda-1) over the nets of `Zone_Hypergraph` is exactly the element
     count of one direction of `points.gathscat()`, which `Partition_Metrics`
     reaches independently; hence no tolerance.  If this fails, `kahypar` is
     minimizing something else. */
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    brick(c.spec, mesh);
    Part::Options opt;
    opt.nparts = c.nparts;
    Part::Zone_Map z2r;
    Part::make(c.method)->assign(mesh, opt, z2r);
    Part::Zone_Hypergraph const h = Part::build_zone_hypergraph(mesh, opt);

    long km1 = 0;
    for (int e = 0; e < h.nnets; ++e) {
      std::set<int> blocks;
      for (int const v : h.pins(e))
        blocks.insert(
            z2r[static_cast<std::size_t>(h.v2z[static_cast<std::size_t>(v)])]);
      km1 += static_cast<long>(blocks.size()) - 1;
    }

    Part::Metrics const m = Part::measure(
        mesh, Part::build_decomposition(mesh, std::move(z2r), c.nparts));
    CHECK(km1 == m.kinds[Part::POINT].duplicated);
  }
}

TEST_CASE("kahypar: it minimizes the traffic the others only approximate",
    "[partition]") {
  /* `block` stands in for the dependency-free methods.  Only the two slower
     presets are asserted against it: the fast one's margin is within its
     run-to-run spread.  The mesh is larger than elsewhere because on 8x6x4
     the gaps do not clear that spread. */
  if (!have_kahypar())
    SKIP("this build was configured without Mt-KaHyPar");

  Brick::Spec spec;
  spec.nx = 12;
  spec.ny = 10;
  spec.nz = 8;
  spec.tet_fraction = 0.5;
  Mesh mesh;
  brick(spec, mesh);
  static constexpr int COUNTS[] = {2, 3, 4, 8, 16};

  auto total_lambda1 = [&](std::string const &method) {
    long sum = 0;
    for (int nparts : COUNTS)
      sum += cost(mesh, method, nparts).kinds[Part::POINT].duplicated;
    return sum;
  };

  long const grid = total_lambda1("block");
  long const edge_cut = have_metis() ? total_lambda1("metis-kway-cut") : -1;

  for (char const *method : KAHYPAR_METHODS) {
    long const got = total_lambda1(method);
    INFO(method << ": " << got << ", block " << grid << ", metis-kway-cut "
                << edge_cut);
    if (edge_cut > 0)
      CHECK(got < edge_cut);
    if (std::string_view{method} != "kahypar")
      CHECK(got < grid);
  }
}

TEST_CASE(
    "kahypar: only the deterministic preset repeats itself", "[partition]") {
  /* Two presets refine in parallel, so thread timing decides the answer even
     though `mt_kahypar_set_seed` is called.  Only `kahypar-det` is asserted
     deterministic.  Hence every `cases()` test gets a different `kahypar`
     partition each run; a failure naming it may not reproduce, and
     `--dump-zone-map` is how to capture one. */
  if (!have_kahypar())
    SKIP("this build was configured without Mt-KaHyPar");

  Mesh mesh;
  brick(big_spec(0.5), mesh);
  Part::Options opt;
  opt.nparts = 8;

  Part::Zone_Map first, second;
  Part::make("kahypar-det")->assign(mesh, opt, first);
  Part::make("kahypar-det")->assign(mesh, opt, second);
  CHECK(first == second);

  /* A different seed may, but need not, give a different answer, so the
     result is only checked to be valid. */
  opt.seed += 1;
  Part::Zone_Map third;
  Part::make("kahypar-det")->assign(mesh, opt, third);
  REQUIRE(third.size() == first.size());
  for (std::size_t z = 0; z < third.size(); ++z)
    REQUIRE(third[z] < opt.nparts);
}

/* -------------------------------- rank order ------------------------------ */

namespace {

std::vector<int> identity_order(int nparts) {
  std::vector<int> v(static_cast<std::size_t>(nparts));
  std::iota(v.begin(), v.end(), 0);
  return v;
}

//! Does `order` give every part a rank of its own, from the ones `mach` has?
bool is_rank_order(std::vector<int> const &order, Part::Machine const &mach) {
  std::set<int> const seen(order.begin(), order.end());
  return seen.size() == order.size() && *seen.begin() >= 0 &&
      *seen.rbegin() < mach.nranks;
}

} // namespace

TEST_CASE(
    "reorder: the machine counts hops between rank numbers", "[partition]") {
  /* Four ranks per node and two nodes per switch.  The placement assumes the
     distance is symmetric and zero on the diagonal. */
  Part::Machine const mach = Part::parse_machine("4x2", 16);
  REQUIRE(mach.nranks == 16);
  REQUIRE(mach.depth() == 2);

  CHECK(mach.distance(0, 3) == 0); // one node
  CHECK(mach.distance(12, 15) == 0);
  CHECK(mach.distance(0, 4) == 1); // one switch, two nodes
  CHECK(mach.distance(3, 7) == 1);
  CHECK(mach.distance(8, 15) == 1);
  CHECK(mach.distance(0, 8) == 2); // nothing in common
  CHECK(mach.distance(7, 8) == 2);

  for (int a = 0; a < 16; ++a) {
    CHECK(mach.distance(a, a) == 0);
    for (int b = 0; b < 16; ++b) {
      CHECK(mach.distance(a, b) == mach.distance(b, a));
      CHECK(mach.distance(a, b) <= mach.depth());
    }
  }

  /* A trailing level covering everything is implied, so a job that fits in
     one node has nothing to choose between its ranks -- and one rank per
     node is the other end of the same statement. */
  Part::Machine const one_node = Part::parse_machine("64", 8);
  for (int a = 0; a < 8; ++a)
    for (int b = 0; b < 8; ++b)
      CHECK(one_node.distance(a, b) == 0);

  Part::Machine const spread = Part::parse_machine("1", 8);
  CHECK(spread.distance(0, 0) == 0);
  CHECK(spread.distance(0, 1) == 1);
  CHECK(spread.distance(0, 7) == 1);

  for (char const *bad : {"", "0", "4x", "x4", "4xx2", "node", "-2", "4x0"}) {
    INFO('"' << bad << '"');
    CHECK_THROWS_AS(Part::parse_machine(bad, 8), std::invalid_argument);
  }
}

TEST_CASE("reorder: renaming the ranks moves the traffic it does not create",
    "[partition]") {
  /* Renaming must leave every number the methods compete over unchanged.
     The comm matrix is not simply permuted, though: `Owner_Rule::LOWEST_RANK`
     picks a shared entity's SOURCE by rank number, so renaming changes who
     sends to whom.  Hence `place_ranks` rebuilds and re-measures. */
  constexpr int NPARTS = 8;
  Mesh mesh;
  brick(big_spec(0.4), mesh);
  Part::Options opt;
  opt.nparts = NPARTS;
  Part::Zone_Map z2r;
  Part::make("slab-x")->assign(mesh, opt, z2r);

  Part::Metrics const before =
      Part::measure(mesh, Part::build_decomposition(mesh, z2r, NPARTS));

  std::vector<int> const order{5, 2, 7, 0, 3, 6, 1, 4};
  Part::Zone_Map moved = z2r;
  Part::apply_rank_order(order, moved);
  Part::Metrics const after = Part::measure(
      mesh, Part::build_decomposition(mesh, std::move(moved), NPARTS));

  CHECK(after.kinds[Part::POINT].duplicated ==
      before.kinds[Part::POINT].duplicated);
  CHECK(after.cut_faces == before.cut_faces);
  CHECK(after.cut_face_points == before.cut_face_points);
  CHECK(after.interior_faces == before.interior_faces);
  CHECK(after.total_comm_elems() == before.total_comm_elems());
  CHECK(
      after.kinds[Part::ZONE].imbalance == before.kinds[Part::ZONE].imbalance);
  for (int k = 0; k < Part::NKINDS; ++k) {
    INFO(Part::kind_name(k));
    auto const &a = before.kinds[static_cast<std::size_t>(k)];
    auto const &b = after.kinds[static_cast<std::size_t>(k)];
    CHECK(b.duplicated == a.duplicated);
    CHECK(b.total_local == a.total_local);
    CHECK(b.total_ghost == a.total_ghost);
  }

  /* The total is invariant; the permuted matrix is not the rebuilt one. */
  long permuted_total = 0, disagreements = 0;
  for (int a = 0; a < NPARTS; ++a)
    for (int b = 0; b < NPARTS; ++b) {
      permuted_total += before.sent(a, b);
      if (after.sent(order[static_cast<std::size_t>(a)],
              order[static_cast<std::size_t>(b)]) != before.sent(a, b))
        disagreements += 1;
    }
  CHECK(permuted_total == after.total_comm_elems());
  CHECK(disagreements > 0);

  Part::Machine const mach = Part::parse_machine("4", NPARTS);
  std::int64_t const predicted = Part::hop_cost(before, mach, order);
  std::int64_t const achieved =
      Part::hop_cost(after, mach, identity_order(NPARTS));
  INFO("predicted " << predicted << ", achieved " << achieved);
  CHECK(std::abs(predicted - achieved) < predicted / 100);

  /* And the two ways of getting it wrong are refused rather than silently
     truncated, because both would produce a partition that is well formed
     and not the one asked for. */
  CHECK_THROWS_AS(Part::hop_cost(before, mach, identity_order(NPARTS - 1)),
      std::invalid_argument);
  Part::Zone_Map copy = z2r;
  CHECK_THROWS_AS(Part::apply_rank_order(std::vector<int>{0, 1, 2}, copy),
      std::invalid_argument);
  CHECK_THROWS_AS(
      Part::reorder_ranks(before, Part::parse_machine("2", NPARTS - 1)),
      std::invalid_argument);
}

TEST_CASE(
    "reorder: a scrambled numbering is put back together", "[partition]") {
  /* Eight slabs on two nodes of four.  `slab-x`'s numbering puts one cut
     across the nodes and must be left alone; interleaving puts every cut
     across, and placement must recover.  The recovered order differs from
     the natural one, and so does which holder sources a shared point, so the
     bound is a percent of the natural cost rather than equality. */
  constexpr int NPARTS = 8;
  Mesh mesh;
  brick(big_spec(0.4), mesh);
  Part::Options opt;
  opt.nparts = NPARTS;
  Part::Zone_Map natural;
  Part::make("slab-x")->assign(mesh, opt, natural);

  Part::Machine const mach = Part::parse_machine("4", NPARTS);
  auto const id = identity_order(NPARTS);
  Part::Decompose_Options const dopt;

  Part::Rank_Order const kept =
      Part::place_ranks(mesh, natural, NPARTS, dopt, mach);
  CHECK(kept.before > 0);
  CHECK(kept.order == id);
  CHECK(kept.after == kept.before);

  std::vector<int> const interleaved{0, 4, 1, 5, 2, 6, 3, 7};
  Part::Zone_Map scrambled = natural;
  Part::apply_rank_order(interleaved, scrambled);

  Part::Rank_Order const fixed =
      Part::place_ranks(mesh, scrambled, NPARTS, dopt, mach);
  REQUIRE(is_rank_order(fixed.order, mach));
  INFO("natural " << kept.before << ", interleaved " << fixed.before
                  << ", recovered " << fixed.after);
  CHECK(fixed.before > 5 * kept.before);
  CHECK(fixed.after < fixed.before);
  CHECK(fixed.after <= kept.before + kept.before / 100);
}

TEST_CASE(
    "reorder: it never costs more than the order it was given", "[partition]") {
  /* Placement is not optimal (it is a quadratic assignment problem), but it
     must never cost more than the order given.  On a flat machine the
     method's numbering must survive untouched. */
  for (Case const &c : cases()) {
    INFO(c.describe());
    Mesh mesh;
    brick(c.spec, mesh);
    Part::Options opt;
    opt.nparts = c.nparts;
    Part::Zone_Map z2r;
    Part::make(c.method)->assign(mesh, opt, z2r);
    Part::Decompose_Options const dopt;
    auto const id = identity_order(c.nparts);

    Part::Rank_Order const placed = Part::place_ranks(
        mesh, z2r, c.nparts, dopt, Part::parse_machine("2x2", c.nparts));
    REQUIRE(is_rank_order(placed.order, Part::parse_machine("2x2", c.nparts)));
    CHECK(placed.after <= placed.before);

    Part::Rank_Order const flat = Part::place_ranks(
        mesh, z2r, c.nparts, dopt, Part::parse_machine("1024", c.nparts));
    CHECK(flat.before == 0);
    CHECK(flat.order == id);
  }
}
