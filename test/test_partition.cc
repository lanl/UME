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
#include "Ume/mesh_audit.hh"
#include "Ume/partition_check.hh"
#include <algorithm>
#include <array>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <cmath>
#include <cstdint>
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

    A library balances to a *ratio* instead -- `Options::imbalance` -- and
    reaches it approximately, being a heuristic.  It also cannot do better
    than the granularity of the mesh, and on a partition this small a single
    zone is several percent of the mean, so the ratio alone would be a bound
    no method could meet.  The looser of the two is therefore what METIS is
    held to, with the granularity term counted once per bisection level:
    `metis-rb` halves the graph ceil(log2 k) times and each halving can spend
    a zone's weight, where the k-way methods refine a whole partition at once.

    Measured on this mesh, the k-way methods stay inside the *strict* bound
    everywhere and `metis-rb` does not: 11 zones against a mean of 9.75 at
    four parts, and 6 against 4.875 at eight. */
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
std::vector<long> part_weights(Part::Zone_Map const &z2r,
    std::vector<int> const &wgt, int nparts) {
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

TEST_CASE("partition: every method covers the real zones exactly",
    "[partition]") {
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

TEST_CASE("partition: the split balances the weight it was given",
    "[partition]") {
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
        INFO(name << " nparts=" << nparts << " vwgt="
                  << static_cast<int>(vwgt));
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
    char const *const name = (axis == 0) ? "slab-x" : (axis == 1) ? "slab-y"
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
    CHECK(std::ranges::is_sorted(order, {}, [&z2r](int z) {
      return z2r[static_cast<std::size_t>(z)];
    }));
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

TEST_CASE("partition: boxes cost less to communicate than slabs",
    "[partition]") {
  /* This is the reason `block` exists.  Four slabs of a 4x4x4 brick cut three
     whole 4x4 planes; four boxes cut one plane and then half of another, so
     the surface they share is smaller -- and it is the surface, not the
     method, that ends up on the wire. */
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

  /* `principal_axis` takes centroids and an index list, so it can be handed a
     cloud directly -- which is a far sharper test of the eigen solver than any
     mesh, whose principal axis is only ever approximately known. */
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
      slab.push_back(Vec3{{static_cast<double>(i), static_cast<double>(j),
          0.0}});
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
  /* This is the reason `rib` exists next to `rcb`.  A long thin brick turned
     45 degrees about z has the same extent along x as along y, so every
     coordinate axis `rcb` can pick cuts the mesh diagonally; the principal
     axis of the centroids is the direction the mesh is actually long in, and
     the cut normal to it is the small cross-section. */
  constexpr int NPARTS = 2;
  Brick::Spec spec;
  spec.nx = 12;
  spec.ny = 2;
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
  /* The principal axis of a *box* of zones is exactly its longest coordinate
     axis, ties included, so `rib` has to reproduce `rcb` here bit for bit
     rather than nearly.  That is a statement about the eigen solver: an
     already-diagonal covariance has to come back as a clean coordinate
     direction, not one rounding error away from one, or the projections it
     sorts by would differ in the last bit and the tie-breaking would wander.

     A cube split by powers of two is the case where every piece stays a box.
     A cut that falls *inside* a column of zones -- which is what a part count
     that does not divide the mesh gives -- leaves a piece with a step in it,
     and the principal axis of a stepped piece is legitimately not a coordinate
     axis.  That is `rib` doing its job, not a disagreement. */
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

TEST_CASE("partition: the two curves differ in exactly one property",
    "[partition]") {
  /* Both curves have to be bijections onto `[0, 8^bits)` -- a curve that
     misses a lattice cell or visits one twice would order the zones by
     something that is not a curve at all -- and the whole difference between
     them is what happens between consecutive indices.  The Hilbert curve
     always steps to a neighbouring cell; the Z-order curve jumps the width of
     the block it is leaving every time it crosses a power-of-two boundary,
     which is what makes a run of it a worse-shaped part.

     `bits` is a parameter precisely so that this is checkable: at the
     production 21 bits the lattice has 2^63 cells in it. */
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
            std::array<std::uint32_t, 3> const q{
                static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j),
                static_cast<std::uint32_t>(k)};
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
  /* Eight parts of a cube is the case where a curve method has nothing to do
     but be right: the first eight blocks of either curve are the eight
     octants, so both have to produce exactly the parts `block` does -- not
     merely the same communication cost, the same zones.  That pins the
     quantization, the ordering and the run-splitting together, and neither the
     order the curve visits the octants in nor the part numbering matters, so
     the parts are compared as a set. */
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
  /* This is the reason `hilbert` exists next to `morton`.  Where the part
     count divides the curve into whole blocks the two agree exactly -- the
     octant test above is that case -- so the comparison has to be made at the
     counts where a run gets cut inside a block, and it is Morton's jump across
     that cut that costs.

     The claim is about the method over a range of part counts, not about any
     one of them: a count whose cuts happen to fall near a block boundary can
     land either way, and n=6 here does favour Morton.  That is the phenomenon
     rather than noise, so the test sums the sweep instead of pretending each
     count is a separate result. */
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

    /* Whichever of the two wins, a curve follows the mesh in all three
       dimensions where a slab only follows one -- but only once there are
       enough parts for that to be worth anything.  Three parts of a cube is
       two cuts, and the two smallest cuts available are the two planes a slab
       stack makes; a curve cannot beat that and does not.  By four the slab's
       parts are plates and the gap opens and keeps widening. */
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
  /* The deal runs over the *real* zones, not over the raw zone index.  On a
     `gen_brick` mesh every boundary zone is appended after every real one, so
     a raw `z % nparts` would agree with this here and disagree on a mesh whose
     boundary zones are interleaved; the mixed brick's Kuhn subdivision is
     enough to make the two orders different arithmetic. */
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

    /* Dealing balances the *count* exactly, which is not the same thing as
       balancing the weight -- the reason every other built-in method goes
       through `split_sorted` instead. */
    std::vector<long> n(static_cast<std::size_t>(nparts), 0);
    for (int const z : v)
      n[static_cast<std::size_t>(z2r[static_cast<std::size_t>(z)])] += 1;
    CHECK(*std::ranges::max_element(n) - *std::ranges::min_element(n) <= 1);
  }
}

TEST_CASE("partition: a scattered partition pays for its scattering",
    "[partition]") {
  /* Why these two methods are worth having: they are the control the good
     methods are measured against, and the decomposition machinery's hardest
     case.  Almost every face is a cut face, so every layout rule that a
     compact method exercises once gets exercised everywhere.

     The brick is 5 wide against 8 parts so that neither method's period can
     line up with the mesh's rows -- see the aliasing test below, which is what
     happens when it does. */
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

  /* `random` reaches the other half of the worst case as well: every rank
     talks to every other, so the latency cost is the complete graph and no
     rank ordering can help it.  `roundrobin` gets close but is not guaranteed
     to -- its deal is periodic, and a period is something a mesh can be
     commensurate with. */
  CHECK(rnd.mean_neighbors == static_cast<double>(NPARTS - 1));
  CHECK(rr.mean_neighbors > box.mean_neighbors);
}

TEST_CASE("partition: round robin aliases against the mesh it deals over",
    "[partition]") {
  /* `roundrobin` is described as the deliberate worst case, and over a sweep
     of part counts it is.  It is not one pointwise, and the exception is
     structural rather than lucky: the deal has period `nparts`, a brick's
     zones come out in rows of `nx`, and when `nparts` divides that row every
     zone of a given part lands at the same x.  The deal is then a slab stack
     -- not approximately, but the identical zone map -- and it beats `block`
     on neighbor count.

     Worth pinning because it is the shape of every result this method is used
     to produce: a worst case that is only a worst case on average is one that
     has to be swept, not sampled. */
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
  CHECK(m_rr.kinds[Part::POINT].duplicated >
      m_box.kinds[Part::POINT].duplicated);
  CHECK(m_rr.max_neighbors < m_box.max_neighbors);
}

TEST_CASE("partition: the seed alone decides the shuffle", "[partition]") {
  /* What `--seed` is worth depends entirely on this.  The shuffle is
     hand-rolled rather than `std::shuffle` precisely so that it holds across
     standard libraries too, which no test here can check -- but a seed that
     did not even reproduce within one build would not be worth the option. */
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
      bool const together_a = a[static_cast<std::size_t>(x)] ==
          a[static_cast<std::size_t>(y)];
      bool const together_c = c[static_cast<std::size_t>(x)] ==
          c[static_cast<std::size_t>(y)];
      if (together_a != together_c) {
        split_differently = true;
        break;
      }
    }
  CHECK(split_differently);
}

TEST_CASE("partition: the dual graph is the mesh's own adjacency",
    "[partition]") {
  /* Everything `bfs` knows about the mesh comes through here, and every
     library method in phase 4 will be handed these four arrays directly, so
     the shape is checked rather than assumed: a symmetric CSR over the real
     zones only, with ascending rows and no self loops. */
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
        REQUIRE(g.weights(b)[static_cast<std::size_t>(it - back.begin())] ==
            w[i]);
      }
    }

    /* The edges are the faces with a real zone on each side, which
       `Partition_Metrics` counts by walking the faces rather than by building
       a graph.  The two agreeing pins the graph against code that shares
       nothing with it -- and says that no pair of zones in any of these
       meshes shares two faces, which is what would make the two differ. */
    Part::Metrics const m = Part::measure(mesh,
        Part::build_decomposition(mesh,
            Part::Zone_Map(static_cast<std::size_t>(mesh.zones.size()), 0),
            1));
    CHECK(static_cast<long>(g.adjncy.size()) == 2 * m.interior_faces);
  }
}

TEST_CASE("partition: the dual graph weighs the edges it was asked to",
    "[partition]") {
  /* `--edge-weight` had nothing behind it until the dual graph landed.  The
     cells are deliberately not cubes, so the three choices give three
     different graphs rather than three spellings of the same one. */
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
    std::array<int, 3> const want_area{Part::AREA_SCALE, Part::AREA_SCALE / 2,
        Part::AREA_SCALE / 4};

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
  /* The dual graph is checked above against `Metrics::interior_faces`, which
     walks the mesh a different way; there is no such second opinion for the
     nets, so this checks them against `m:p>zs` itself and against the
     structure the C API requires -- row starts monotone from 0, pins in
     range, ascending and distinct within a net. */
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

TEST_CASE("partition: growing a part never looks at a coordinate",
    "[partition]") {
  /* This is what `bfs` is for.  Every other zero-dependency method sorts the
     zones by something derived from `pcoord`, so a mesh whose shape misleads
     -- one that doubles back on itself, or whose cells vary wildly in size --
     misleads them; `bfs` sees only which zones share a face.  A brick has no
     such shape to be misled by, so the property is shown directly instead:
     move the points anywhere at all and the answer does not change. */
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
  /* Nothing downstream requires a part to be connected, but a part in two
     pieces has two surfaces to pay for, so this is the property the growth
     rule is buying.  It is not a theorem: each bisection carves a region out
     of the piece it is given, and the *remainder* of that piece can fall in
     two, after which the next region down that branch has to restart.  Both
     the property and its limit are pinned, because a method that quietly
     stopped being contiguous would still pass every other test here. */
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
    /* Refinement has no notion of connectedness at all: it swaps whichever
       pair of zones buys the most boundary, and nothing stops one of them from
       being the neck of a part.  Measured, none ever is -- `bfs-kl` meets the
       same bound as `bfs` at every count here -- and the reason is that the
       gain rule is already most of a connectedness rule: a zone whose removal
       would split a part is one with few edges left inside it, which is to say
       one that costs little to give up and that the sweep therefore does not
       reach for.  Little, though, is not nothing, so the two methods share the
       bound rather than the argument. */
    for (char const *method : {"bfs", "bfs-kl"}) {
      INFO(method);
      Part::Zone_Map z2r;
      Part::make(method)->assign(mesh, opt, z2r);
      CHECK(most_pieces(g, z2r) <= (nparts <= 12 ? 1 : 2));
    }
  }
}

TEST_CASE("partition: a grown cut competes with a geometric one",
    "[partition]") {
  /* A brick is the mesh the geometric methods were written for, so matching
     `block` here is the most that can be asked of a method that never looks
     at a coordinate -- and `bfs` does match it, exactly, at 2, 3 and 8 parts.
     Where it falls behind it is by under a third, not by a factor: the greedy
     grows a shell before it grows a slab, so a cut can settle on the wrong
     one of a piece's two natural planes.  That gap is exactly what a
     refinement pass over the grown boundary is for, and it is the reason this
     bound is stated as a ratio rather than as the numbers of the day. */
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

TEST_CASE("partition: refinement pays for the growth's mistakes",
    "[partition]") {
  /* `bfs` cannot go back.  A region stops the moment it is heavy enough, and
     whatever boundary its frontier happened to have at that step is the cut.
     `bfs-kl` walks that boundary afterwards, swapping a zone of each half at a
     time and keeping the best position it reaches; this is what that is worth.

     **Summed over part counts, not pointwise, and that is a finding rather
     than a presentational choice.**  Refining a cut hands the recursion a
     different pair of halves, so a better cut at one level can leave a
     worse-shaped piece below it.  Over 2..32 parts of the two meshes here,
     fifteen percent of the individual figures go the wrong way -- the hex
     brick at six parts is the worst, 120 cut faces against `bfs`'s 112.  What
     holds is the total. */
  //! The two costs the refinement is aimed at, and the one it minimizes
  /*! Kernighan--Lin works on the dual graph, so `cut_faces` is the objective
      it can be held to directly and `duplicated` is the traffic that objective
      stands in for.  Both are reported, because a method that improved the one
      it optimizes and not the one that matters would be no use. */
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
    /* Every zone weighs the same and the mesh is a box, so the growth had
       little to get wrong and there is correspondingly little to win back:
       446 cut faces against 440, and 700 duplicated points against 694.  The
       test is here so that a refinement that started *costing* something on
       the easy mesh would be caught. */
    Mesh mesh;
    brick(spec, mesh);
    for (Field const &f : FIELDS) {
      INFO(f.name);
      CHECK(sum(mesh, "bfs-kl", f) < sum(mesh, "bfs", f));
    }
  }

  SECTION("on a brick whose weights and shape disagree") {
    /* Half the cells subdivided into tets: the zones now differ eightfold in
       weight, the greedy has more to get wrong, and the refinement wins back
       correspondingly more than it does on the plain brick -- 611 cut faces
       against 629 and 777 duplicated points against 790, which is 2.9% and
       1.6% where the plain brick gave 1.3% and 0.9%.

       It does not win back enough to catch the grid.  `block` scores 548 and
       697 on this mesh, so `bfs` is 15% and 13% worse than a method that
       reads the coordinates, and the refinement closes that to 11% on both
       counts without crossing it.

       Which tet layout `--tet-fraction 0.4` produces is a draw from
       `Spec::seed`, and these margins are the outcome of a heuristic on one
       such draw: an earlier layout gave the refinement a tenth of the traffic
       back and put it just ahead of `block`.  So only the direction is
       asserted here, and only where it holds with room to spare. */
    spec.tet_fraction = 0.4;
    Mesh mesh;
    brick(spec, mesh);
    for (Field const &f : FIELDS) {
      INFO(f.name);
      CHECK(sum(mesh, "bfs-kl", f) < sum(mesh, "bfs", f));
    }
    /* That the grid beats the growth here is what makes this the mesh worth
       refining on.  Whether refinement ever overtakes it is left unasserted:
       it did on one layout and does not on this one, so a test either way
       would be pinning down the draw rather than the method. */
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
Part::Metrics cost(Mesh &mesh, std::string const &method, int nparts,
    Part::Options opt = {}) {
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
  /* The point of this one is the marshalling rather than the partitioning.
     `Zone_Graph` is handed over as four separate arrays through a width of
     `idx_t` that is a property of how METIS was built, and getting any of it
     wrong -- a row start off by one, the vertex and edge weights swapped, an
     `int` array passed to a 64-bit `idx_t` build -- gives METIS a different
     graph rather than an error.  A different graph does not land on the
     optimum, and on a brick split by powers of two the optimum is known: it
     is the grid, which is what `block` produces.

     Measured: 24, 56, 104 and 152 cut faces at 2, 4 and 8 and 16 parts, for
     both of the methods that minimize the cut.  `metis-kway-vol` is left out
     because it is not one of them -- it lands on 32 and 62 at two and four
     parts, and only rejoins the grid at eight, which is the same measurement
     the objective test below makes rather than a defect. */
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
      CHECK(m.cut_faces == box.cut_faces);
      CHECK(m.kinds[Part::POINT].duplicated ==
          box.kinds[Part::POINT].duplicated);
    }
  }

  /* Three parts of an 8x6x4 brick is the count the grid cannot shape well --
     `dims_create` has to give the whole factor to one axis -- and it is where
     a graph partitioner is free to do better.  It does: 52 cut faces against
     `block`'s 62 and the best geometric answer's 54. */
  Part::Metrics const three = cost(mesh, "metis-kway-cut", 3);
  CHECK(three.cut_faces < cost(mesh, "block", 3).cut_faces);
  CHECK(three.cut_faces < cost(mesh, "rib", 3).cut_faces);
}

TEST_CASE("metis: a mesh whose weights and shape disagree is where it wins",
    "[partition]") {
  /* On a brick of equal cells the geometric methods are already optimal, so
     the library cannot earn its dependency there.  Mix tets into it and the
     zones stop weighing the same: a cut that is in the right place
     geometrically is now in the wrong place by weight, and balancing the
     weight is what pulls the boundary off the plane.

     Summed over 2, 3, 4, 8 and 16 parts, `metis-kway-cut` cuts 567 faces
     against the best dependency-free method's 601 (`block`), which is the
     comparison made here.  Pointwise it is *not* uniformly better -- it loses
     at 2 parts (41 against `morton`'s 32) and at 4 (88 against `hilbert`'s
     80) and wins the other three -- so a sweep is what shows the difference
     and a single part count would not. */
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

TEST_CASE("metis: the objective it is asked for is the one it minimizes",
    "[partition]") {
  /* `METIS_OPTION_OBJTYPE` is the whole reason `metis-kway-cut` and
     `metis-kway-vol` are two methods rather than one, and an option that
     never reached METIS would leave them producing identical answers.  They
     do not: asking for the edge cut cuts 24 faces of an 8x6x4 brick in two
     where asking for the volume surrogate cuts 32.

     Which of the two better predicts what actually goes on the wire is the
     experiment, not the assertion, and the answer so far is neither
     flattering nor uniform -- summed over the same part counts as above, the
     cut objective wins `point_lambda1` as well, 621 against 650 on this mesh.
     The volume surrogate is a vertex-based estimate of communication, and the
     gap between it and Sum(lambda-1) is exactly the gap Mt-KaHyPar's
     connectivity objective is meant to close. */
  if (!have_metis())
    SKIP("this build was configured without METIS");

  Mesh mesh;
  brick(big_spec(), mesh);
  for (int nparts : {2, 3, 4}) {
    INFO("nparts=" << nparts);
    CHECK(cost(mesh, "metis-kway-cut", nparts).cut_faces <
        cost(mesh, "metis-kway-vol", nparts).cut_faces);
  }
}

TEST_CASE("metis: the part counts METIS declines are answered anyway",
    "[partition]") {
  /* METIS takes neither a single part nor more parts than it has vertices,
     and both are things a user types.  Each has one sensible answer, and it
     has to be the same answer the built-in methods give or the sweep's
     contracts would hold for some methods and not others. */
  if (!have_metis())
    SKIP("this build was configured without METIS");

  Brick::Spec spec;
  spec.nx = 2;
  spec.ny = 1;
  spec.nz = 1;
  Mesh mesh;
  brick(spec, mesh);
  std::vector<int> const real = Part::real_zones(mesh);
  REQUIRE(real.size() == 2);

  Part::Options opt;
  Part::Zone_Map z2r;
  for (char const *method : {"metis-kway-cut", "metis-kway-vol", "metis-rb"})
    for (int nparts : {1, 2, 3, 5}) {
      INFO(method << " nparts=" << nparts);
      opt.nparts = nparts;
      REQUIRE_NOTHROW(Part::make(method)->assign(mesh, opt, z2r));

      std::vector<int> got;
      for (int const z : real)
        got.push_back(z2r[static_cast<std::size_t>(z)]);
      /* Ascending from part 0 whenever the zones run out, which is what
         `split_sorted` does with the same shortage; the two zones land in
         different parts as soon as there are two parts to hold them. */
      if (nparts == 1)
        CHECK(got == std::vector<int>{0, 0});
      else
        CHECK(got == std::vector<int>{0, 1});
    }
}

TEST_CASE("partition: nparts must be positive", "[partition]") {
  Mesh mesh;
  brick(mixed_spec(), mesh);
  Part::Options opt;
  Part::Zone_Map z2r;
  for (int bad : {0, -1}) {
    opt.nparts = bad;
    CHECK_THROWS_AS(Part::make("linear")->assign(mesh, opt, z2r),
        std::invalid_argument);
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
       << " tets=" << spec.tet_fraction << ' ' << method << " nparts="
       << nparts;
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
      /* Every method this build can run goes through the audit, the cross-rank
         check and the metrics, so a method joins the sweep by being registered
         rather than by being remembered. */
      for (std::string const &method : Part::methods())
        for (int n : {1, 2, 3, 4, 7, 8})
          c.push_back({spec, method, n});
    return c;
  }();
  return v;
}

Part::Decomposition decompose(Mesh &mesh, Case const &c,
    Part::Decompose_Options const &dopt = {}) {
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
    auto const &s2f = mesh.ds->caccess_intv("m:s>f");
    auto const &s2e = mesh.ds->caccess_intv("m:s>e");
    auto const &s2p1 = mesh.ds->caccess_intv("m:s>p1");
    auto const &s2p2 = mesh.ds->caccess_intv("m:s>p2");
    auto const &s2c1 = mesh.ds->caccess_intv("m:s>c1");
    auto const &s2c2 = mesh.ds->caccess_intv("m:s>c2");
    auto const &s2s3 = mesh.ds->caccess_intv("m:s>s3");
    auto const &s2s4 = mesh.ds->caccess_intv("m:s>s4");
    auto const &s2s2 = mesh.ds->caccess_intv("m:s>s2");
    auto const &c2z = mesh.ds->caccess_intv("m:c>z");
    auto const &c2p = mesh.ds->caccess_intv("m:c>p");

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
/*! This is the audit invariant a cut face is most likely to break -- it is
    what the R3 fix in `mesh_audit.cc` exists to state correctly -- and it is
    decided entirely by which sides get imported, so it can be checked before
    any mesh is built out of the layouts. */
long lonely_facets(Mesh const &mesh, Part::Decomposition const &d) {
  auto const &s2f = mesh.ds->caccess_intv("m:s>f");
  auto const &s2e = mesh.ds->caccess_intv("m:s>e");
  long lonely = 0;
  for (int r = 0; r < d.nparts; ++r) {
    std::vector<std::pair<int, int>> fe;
    for (int i = 0; i < d.sides.size(r); ++i) {
      int const s = d.sides.global_index(r, i);
      fe.emplace_back(s2f[static_cast<std::size_t>(s)],
          s2e[static_cast<std::size_t>(s)]);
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
  /* Ghost_Depth::NONE is offered as a diagnostic, and this is what it costs:
     the invariant above stops holding the moment a face is cut, which is the
     whole reason a decomposition carries ghost zones at all. */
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

TEST_CASE("decompose: boundary zones follow their real zone", "[partition]") {
  Case c{mixed_spec(), "slab-y", 3};
  Mesh mesh;
  Part::Decomposition const d = decompose(mesh, c);
  auto const &s2z = mesh.ds->caccess_intv("m:s>z");
  auto const &s2s2 = mesh.ds->caccess_intv("m:s>s2");
  auto const &smask = mesh.sides.mask;
  auto const &zmask = mesh.zones.mask;

  int checked = 0;
  for (int s = 0; s < mesh.sides.size(); ++s) {
    if (smask[s] >= 0)
      continue;
    int const z = s2z[static_cast<std::size_t>(s)];
    if (zmask[z] >= 0)
      continue; // phantom-sides-only: the side is in the real zone already
    int const real = s2z[static_cast<std::size_t>(
        s2s2[static_cast<std::size_t>(s)])];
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

  CHECK_THROWS_AS(Part::build_decomposition(mesh, z2r, 0), std::invalid_argument);
  CHECK_THROWS_AS(
      Part::build_decomposition(mesh, Part::Zone_Map{0, 1}, 2),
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

TEST_CASE("partition: scarce zones fill the low parts", "[partition]") {
  /* Asking for more parts than there are zones is a legitimate thing to do by
     accident, and the answer has to be "the first n parts get one zone each".
     The weight rule alone would put a lone zone at its weight midpoint --
     part k/2 -- leaving part 0 empty, and an empty part 0 is the one that
     tends to be looked at first. */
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
     identity, so this compares every stored array of a real mesh against
     itself through the whole renumbering path -- the cheapest test available
     that a map was not quietly permuted, and the reason `Mesh::operator==`
     had to learn about faces first. */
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
      bool const ok = SOA_Idx::audit(part, report, SOA_Idx::Audit_Options{}).ok();
      INFO(report.str());
      CHECK(ok);
    }
  }
}

TEST_CASE("extract: degenerate part counts still produce valid meshes",
    "[partition]") {
  /* One cell, and more parts than there are zones to fill them.  An empty
     part is a real outcome of asking for more ranks than the mesh can feed,
     and it has to come out as a well-formed empty mesh rather than a crash. */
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
  /* The side-car is the only record of what a partition's entities used to be
     called -- a `.ume` file has nowhere to put it -- so a run comparing itself
     against a serial one is trusting this file completely.  What is checked
     here is that it survives the trip through text and still agrees with the
     layouts it came from, kind by kind and rank by rank. */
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
  /* The same property `extract: one part reproduces the input mesh` rests on,
     seen from the side-car: at one rank nothing is renumbered, so a reference
     run reads its own zone indices back unchanged and the comparison it
     anchors is against the serial mesh rather than against a relabeling. */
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

//! A three-way split of the mixed brick, for the tests that break one on purpose
struct Split {
  Mesh mesh;
  std::vector<std::unique_ptr<Mesh>> parts;
  Split() {
    Case const c{mixed_spec(), "slab-x", 3};
    Part::Decomposition const d = decompose(mesh, c);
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
    INFO(report.str());
    CHECK(res.ok());
    CHECK(res.problems == 0);
    CHECK(res.checks > 0);
  }
}

/* The reference datasets differ from Decompose's output in two ways that the
   cross-rank checks used to call errors: feeding a ghost does not make an
   entity a SOURCE there, and the shared points, edges and faces get copy
   records of their own alongside the ghosts'.  Rewriting a decomposition into
   that shape must not change the verdict. */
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
  /* The failure this file exists for.  Swapping two entries of one copy list
     leaves every length, comm type and mask right, and leaves each rank
     passing `mesh_audit` on its own -- but the two ranks now disagree about
     which entity position 0 of the buffer holds, so every gather would put
     the values on the wrong points.  Nothing local can see it. */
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

TEST_CASE("check: a ghost pointed at the wrong source is caught",
    "[partition]") {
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
  /* The whole point of measuring the `Decomposition` rather than the meshes
     is that a method sweep never has to build them.  That is only worth
     anything if the two agree exactly, so every counter is pinned against the
     mesh it predicts -- including the send matrix, which is the one a reader
     is most likely to take on trust. */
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
  /* Reporting these numbers is only useful if they can tell a good
     decomposition from a bad one, so here is the worst one available.  Every
     face of the mesh is cut, so every rank talks to every other -- which is
     the latency half of the story -- and every point it holds is shared. */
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

TEST_CASE("partition: the nets count the traffic the metrics do",
    "[partition]") {
  /* The claim the whole Mt-KaHyPar dependency rests on, and it needs no
     library to check.  Sum(lambda-1) over the nets of `Zone_Hypergraph` is
     not a model of UME's point exchange: it is the count of elements in one
     direction of one `points.gathscat()`, which `Partition_Metrics` arrives
     at from entirely the other end, by building the decomposition and
     counting the copies `extract` will make.

     So the two are held against each other over the whole sweep -- every
     method this build has, every part count, three meshes -- and no tolerance
     appears, because they are the same number.  Were this to fail, the
     hypergraph would have stopped describing the mesh being decomposed and
     `kahypar` would be minimizing something else. */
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
  /* The headline experiment.  Every other method here minimizes something
     *correlated* with what goes on the wire -- cut faces, a volume
     surrogate, surface area -- and Mt-KaHyPar minimizes the traffic itself,
     so the question is whether the difference is worth a dependency.

     Measured over 2, 3, 4, 8 and 16 parts of a 12x10x8 half-tet brick, as
     `point_lambda1` summed: 1806 for `metis-kway-cut`, 1729 for `block` --
     which is the best of the dependency-free methods here, and is used as
     their representative rather than sweeping all nine of them at this size.
     Against those, over repeated runs, `kahypar` lands between 1666 and 1712,
     `kahypar-quality` between 1592 and 1649, and `kahypar-det` on 1612 every
     time.

     So all three beat the graph edge cut comfortably, and that is asserted
     for all three.  Only the two slower presets are asserted against `block`:
     the fast one does beat it in every run measured, but by around one
     percent against a spread of nearly three, which would be a flake rather
     than a finding.

     The margins are why this mesh is bigger than the one the rest of the file
     uses.  On the 8x6x4 brick everything lands within a couple of percent of
     everything else -- a brick split by powers of two is nearly optimal
     already -- and the gap does not clear the run-to-run spread. */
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

TEST_CASE("kahypar: only the deterministic preset repeats itself",
    "[partition]") {
  /* `Options::seed` promises that fixing it fixes the partition, and two of
     these three presets cannot keep that promise: they refine in parallel,
     and which thread reaches a move first decides the answer.  That is not a
     seed the library forgot to use -- `mt_kahypar_set_seed` is called before
     every run here -- and it is why `kahypar-det` exists.

     What is asserted is only that the deterministic preset is deterministic,
     within one process and one thread pool.  That the other two are *not* is
     a measurement rather than a contract: on a small enough mesh they will
     agree by luck, so requiring them to differ would be the flaky test.

     The consequence for the rest of this file is worth stating plainly: the
     sweep picks its methods up from `Part::methods()`, so every test using
     `cases()` runs on a *different* `kahypar` partition each time it is run.
     That is a fuzz test and a good one -- the audit, the cross-rank check and
     the metrics must hold for any valid zone map -- but a failure of one of
     them naming `kahypar` may not reproduce, and the zone map it happened on
     is gone.  `--dump-zone-map` is how to catch one if it ever happens. */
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

  /* And a different seed is allowed to give a different answer, which is the
     other half of what the option means.  Not required to: the two runs are
     only checked to be valid, since a coarsening that finds the same optimum
     from two seeds is a good partitioner rather than a broken one. */
  opt.seed += 1;
  Part::Zone_Map third;
  Part::make("kahypar-det")->assign(mesh, opt, third);
  REQUIRE(third.size() == first.size());
  for (std::size_t z = 0; z < third.size(); ++z)
    REQUIRE(third[z] < opt.nparts);
}

TEST_CASE("kahypar: the part counts it declines are answered anyway",
    "[partition]") {
  /* As for METIS: one part and more parts than zones are both things a user
     types, each has one sensible answer, and it has to be the same answer
     every other method gives or the sweep's contracts would hold for some
     methods and not others. */
  if (!have_kahypar())
    SKIP("this build was configured without Mt-KaHyPar");

  Brick::Spec spec;
  spec.nx = 2;
  spec.ny = 1;
  spec.nz = 1;
  Mesh mesh;
  brick(spec, mesh);
  std::vector<int> const real = Part::real_zones(mesh);
  REQUIRE(real.size() == 2);

  Part::Options opt;
  Part::Zone_Map z2r;
  for (char const *method : KAHYPAR_METHODS)
    for (int nparts : {1, 2, 3, 5}) {
      INFO(method << " nparts=" << nparts);
      opt.nparts = nparts;
      REQUIRE_NOTHROW(Part::make(method)->assign(mesh, opt, z2r));

      std::vector<int> got;
      for (int const z : real)
        got.push_back(z2r[static_cast<std::size_t>(z)]);
      if (nparts == 1)
        CHECK(got == std::vector<int>{0, 0});
      else
        CHECK(got == std::vector<int>{0, 1});
    }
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

TEST_CASE("reorder: the machine counts hops between rank numbers",
    "[partition]") {
  /* Four ranks per node and two nodes per switch, over sixteen ranks: the
     model is coarse on purpose -- see the header -- so what has to be right
     is only that it puts the boundaries where the spec says, and that it is
     a metric-like thing, symmetric and zero on the diagonal, since the
     placement takes both for granted. */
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
  /* What makes reordering safe to do at all is that the zones which were
     together are still together: every number the methods compete over --
     duplicated points, cut faces, the total on the wire, the load balance --
     is the same, and only the labels have moved.  Were that not so,
     reordering would be a partitioning decision in disguise and would have
     to be measured as one.

     The comm *matrix*, though, is not simply permuted, and this pins that
     because it is the trap in the whole idea.  `Owner_Rule::LOWEST_RANK`
     names the SOURCE of a shared entity by rank number, so an entity held by
     three ranks is a star centred on the lowest-numbered of them and
     renaming moves the centre.  Elements do not appear or vanish -- the
     total is checked to be identical -- but who sends them to whom changes,
     and so does the neighbour count.

     `place_ranks` therefore rebuilds and re-measures instead of trusting the
     matrix it chose from.  Measured here: the prediction is 3961 element-
     hops and the truth is 3957, a tenth of a percent, which is small enough
     to choose from and too large to report. */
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
  CHECK(after.kinds[Part::ZONE].imbalance == before.kinds[Part::ZONE].imbalance);
  for (int k = 0; k < Part::NKINDS; ++k) {
    INFO(Part::kind_name(k));
    auto const &a = before.kinds[static_cast<std::size_t>(k)];
    auto const &b = after.kinds[static_cast<std::size_t>(k)];
    CHECK(b.duplicated == a.duplicated);
    CHECK(b.total_local == a.total_local);
    CHECK(b.total_ghost == a.total_ghost);
  }

  /* Every element still leaves some rank, but not the same one, and the
     permuted matrix is not the rebuilt matrix.  Both halves are asserted:
     the first is the invariant, and the second is the reason `place_ranks`
     exists. */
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
  CHECK_THROWS_AS(
      Part::hop_cost(before, mach, identity_order(NPARTS - 1)),
      std::invalid_argument);
  Part::Zone_Map copy = z2r;
  CHECK_THROWS_AS(
      Part::apply_rank_order(std::vector<int>{0, 1, 2}, copy),
      std::invalid_argument);
  CHECK_THROWS_AS(
      Part::reorder_ranks(before, Part::parse_machine("2", NPARTS - 1)),
      std::invalid_argument);
}

TEST_CASE("reorder: a scrambled numbering is put back together",
    "[partition]") {
  /* Eight slabs in a row on two nodes of four.  The numbering `slab-x`
     produces is already the right one -- ranks 0-3 are one half of the mesh
     and 4-7 the other, so exactly one of the seven cuts crosses between the
     nodes -- and that is the first thing checked: a method whose parts are
     numbered along the mesh must be left alone, or reordering would be
     churn.

     Interleaving the slabs across the two nodes puts *every* cut on the
     wire, which is the worst numbering of this partition and is what a
     launcher assigning ranks round robin over nodes would do to it.  What
     the placement has to do is find its way back, and it does: 4642
     element-hops become 698, against 696 for the natural numbering.

     Those last two are the owner star again.  The order recovered is not the
     one that was scrambled -- it is some other numbering with the same slabs
     on the same two nodes, and which of a shared point's holders sources it
     differs between them.  So the bound here is a percent rather than an
     equality, and the number it is a percent of is the natural numbering's
     cost rather than the scrambled one's. */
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

TEST_CASE("reorder: it never costs more than the order it was given",
    "[partition]") {
  /* The one promise made, over every method this build has, every part count
     and all three meshes.  It is not that the placement is optimal -- this is
     a quadratic assignment problem and nothing here pretends to solve it --
     but that a user who asks for it cannot be made worse off, which is what
     lets `--topology` be added to a sweep without a second thought.  It is
     also a promise that only a measurement can keep, since the matrix the
     order was chosen from is not the matrix it produces.

     A flat machine is the boundary case and is checked in the same loop: with
     nothing to choose between the ranks, the numbering the method produced
     has to survive untouched. */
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
