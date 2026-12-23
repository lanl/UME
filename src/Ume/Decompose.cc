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
  \file Ume/Decompose.cc
*/

#include "Ume/Decompose.hh"
#include "Ume/index_map.hh"
#include "Ume/random.hh"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

namespace Ume {
namespace Part {

char const *kind_name(int const kind) {
  constexpr char const *NAMES[NKINDS]{
      "point", "edge", "face", "zone", "corner", "side", "iota"};
  return (kind >= 0 && kind < NKINDS) ? NAMES[kind] : "?";
}

int Entity_Layout::local_size(int r) const {
  return start[static_cast<std::size_t>(r) + 1] -
      start[static_cast<std::size_t>(r)];
}

int Entity_Layout::ghost_local_size(int r) const {
  return gstart[static_cast<std::size_t>(r) + 1] -
      gstart[static_cast<std::size_t>(r)];
}

int Entity_Layout::local_index(int r, int g) const {
  auto const lo = gid.begin() + start[static_cast<std::size_t>(r)];
  auto const hi = gid.begin() + start[static_cast<std::size_t>(r) + 1];
  auto const it = std::lower_bound(lo, hi, g);
  if (it != hi && *it == g)
    return static_cast<int>(it - lo);

  auto const glo = ggid.begin() + gstart[static_cast<std::size_t>(r)];
  auto const ghi = ggid.begin() + gstart[static_cast<std::size_t>(r) + 1];
  auto const git = std::lower_bound(glo, ghi, g);
  if (git != ghi && *git == g)
    return local_size(r) + static_cast<int>(git - glo);
  return -1;
}

int Entity_Layout::global_index(int r, int l) const {
  int const nl = local_size(r);
  if (l < nl)
    return gid[static_cast<std::size_t>(
        start[static_cast<std::size_t>(r)] + l)];
  return ggid[static_cast<std::size_t>(
      gstart[static_cast<std::size_t>(r)] + l - nl)];
}

namespace {

//! Turn a rank-keyed CSR of global indices round, into entity -> ranks
/*! Position `i` of `gid` belongs to the rank whose range contains it, and
    walking the positions in order visits the ranks in order, so each entity's
    list of ranks comes out ascending. */
CSR invert(std::vector<int> const &start, std::vector<int> const &gid,
    int const nglobal) {
  auto rank_at = [&start](int const i) {
    return static_cast<int>(std::upper_bound(start.begin(), start.end(), i) -
               start.begin()) -
        1;
  };
  return build_csr(
      nglobal, static_cast<int>(gid.size()),
      [&gid](int const i) { return gid[static_cast<std::size_t>(i)]; },
      Keep_All{}, rank_at);
}

} // namespace

void Entity_Layout::index_holders() {
  holders = invert(start, gid, nglobal());
  ghost_holders = invert(gstart, ggid, nglobal());
}

std::array<SOA_Idx::Entity const *, NKINDS> entities(SOA_Idx::Mesh const &m) {
  return {
      &m.points, &m.edges, &m.faces, &m.zones, &m.corners, &m.sides, &m.iotas};
}

namespace {

//! (global index, rank), so that a sort groups the ranks holding one entity
using Pairs = std::vector<std::pair<int, int>>;

void sort_unique(Pairs &pairs) {
  std::ranges::sort(pairs);
  pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
}

//! Lay sorted, deduplicated `pairs` out as a rank-major CSR
/*! Because the input is keyed by global index, the counting sort leaves each
    rank's list in ascending global order -- which is the local index order
    the whole design rests on. */
void to_csr(Pairs const &pairs, int nparts, std::vector<int> &start,
    std::vector<int> &gid) {
  auto rank_of = [&pairs](int const i) {
    return pairs[static_cast<std::size_t>(i)].second;
  };
  auto gid_of = [&pairs](int const i) {
    return pairs[static_cast<std::size_t>(i)].first;
  };
  CSR csr = build_csr(
      nparts, static_cast<int>(pairs.size()), rank_of, Keep_All{}, gid_of);
  start = std::move(csr.start);
  gid = std::move(csr.value);
}

//! SplitMix64 as a hash of `x`: one step from `x`, on a copy
std::uint64_t splitmix64(std::uint64_t x) { return next_random(x); }

//! Pick the SOURCE rank of every global entity from the ranks holding it
/*! `pairs` must be sorted and deduplicated, so the ranks holding one entity
    form an ascending run.  `LEAST_LOADED` counts across the whole entity kind,
    which is the only scale at which balancing SOURCE duty means anything. */
void assign_owners(Pairs const &pairs, int nglobal, int nparts, Owner_Rule rule,
    std::vector<int> &owner) {
  owner.assign(static_cast<std::size_t>(nglobal), -1);
  std::vector<long> load(static_cast<std::size_t>(nparts), 0);

  std::size_t i = 0;
  while (i < pairs.size()) {
    std::size_t j = i;
    while (j < pairs.size() && pairs[j].first == pairs[i].first)
      ++j;
    int const g = pairs[i].first;
    std::span<std::pair<int, int> const> const candidates{
        pairs.data() + i, j - i};

    int chosen = candidates.front().second;
    switch (rule) {
    case Owner_Rule::LOWEST_RANK:
      break;
    case Owner_Rule::HASH:
      chosen = candidates[splitmix64(static_cast<std::uint64_t>(g)) %
          candidates.size()]
                   .second;
      break;
    case Owner_Rule::LEAST_LOADED:
      for (auto const &[gg, r] : candidates)
        if (load[static_cast<std::size_t>(r)] <
            load[static_cast<std::size_t>(chosen)])
          chosen = r;
      break;
    }
    owner[static_cast<std::size_t>(g)] = chosen;
    load[static_cast<std::size_t>(chosen)] += 1;
    i = j;
  }
}

//! The real elements of each zone, from an element-to-zone map
/*! There is no `m:z>s`, so this is a counting sort over the stored map. */
class Zone_Elements {
public:
  Zone_Elements(std::span<int const> const e2z, std::vector<short> const &emask,
      int nzones) {
    int const n = static_cast<int>(emask.size());
    csr_ = build_csr(
        nzones, n,
        [&e2z](int const e) { return e2z[static_cast<std::size_t>(e)]; },
        [&emask](
            int const e) { return emask[static_cast<std::size_t>(e)] >= 1; });
  }

  std::span<int const> operator[](int z) const { return csr_[z]; }

private:
  CSR csr_;
};

//! Throw unless `map` takes every non-ghost element to an index in `[0, n)`
void require_range(char const *elem, char const *target,
    std::span<int const> const map, std::vector<short> const &emask,
    int const n) {
  for (std::size_t e = 0; e < emask.size(); ++e) {
    int const t = map[e];
    if (emask[e] != 0 && (t < 0 || t >= n))
      throw std::invalid_argument(std::string("build_decomposition: ") + elem +
          ' ' + std::to_string(e) + " names " + target + ' ' +
          std::to_string(t) + ", outside [0, " + std::to_string(n) + ")");
  }
}

//! Why `src` is not a serial mesh, or nothing if it is one
std::optional<std::string> not_serial(SOA_Idx::Mesh const &src) {
  if (src.numpe != 1)
    return "it is rank " + std::to_string(src.mype) + " of " +
        std::to_string(src.numpe);
  auto const ents = entities(src);
  for (int k = 0; k < NKINDS; ++k) {
    SOA_Idx::Entity const &e = *ents[static_cast<std::size_t>(k)];
    if (e.ghost_local_size() != 0)
      return std::string("its ") + kind_name(k) + "s [" +
          std::to_string(e.local_size()) + ", " + std::to_string(e.size()) +
          ") are ghosts";
  }
  for (int k = 0; k < NKINDS; ++k) {
    SOA_Idx::Entity const &e = *ents[static_cast<std::size_t>(k)];
    if (!e.myCpys.empty() || !e.mySrcs.empty())
      return std::string("its ") + kind_name(k) + "s have exchange lists";
  }
  return std::nullopt;
}

//! Give every zone that is not a ghost a rank
/*! Real zones take theirs from `z2r`; a boundary zone takes the rank of the
    real zone its phantom sides pair with. */
std::vector<int> zone_ranks(SOA_Idx::Mesh const &src, Zone_Map const &z2r) {
  int const zll = src.zones.size(), sll = src.sides.size();
  auto const &zmask = src.zones.mask;
  auto const &smask = src.sides.mask;
  auto const s2z = host_index_map(*src.ds, "m:s>z");
  auto const s2s2 = host_index_map(*src.ds, "m:s>s2");

  std::vector<int> zrank(static_cast<std::size_t>(zll), -1);
  for (int z = 0; z < zll; ++z)
    if (zmask[z] >= 1)
      zrank[static_cast<std::size_t>(z)] = z2r[static_cast<std::size_t>(z)];

  for (int s = 0; s < sll; ++s) {
    if (smask[s] >= 0)
      continue;
    int const z = s2z[static_cast<std::size_t>(s)];
    if (z < 0 || z >= zll || zmask[z] >= 0 ||
        zrank[static_cast<std::size_t>(z)] >= 0)
      continue;
    int const partner = s2s2[static_cast<std::size_t>(s)];
    if (partner < 0 || partner >= sll)
      continue;
    int const real = s2z[static_cast<std::size_t>(partner)];
    if (real >= 0 && real < zll && zmask[real] >= 1)
      zrank[static_cast<std::size_t>(z)] = z2r[static_cast<std::size_t>(real)];
  }

  for (int z = 0; z < zll; ++z)
    if (zmask[z] != 0 && zrank[static_cast<std::size_t>(z)] < 0)
      throw std::invalid_argument("build_decomposition: zone " +
          std::to_string(z) + " (mask " + std::to_string(zmask[z]) +
          ") could not be traced back to a real zone");
  return zrank;
}

} // namespace

Decomposition build_decomposition(SOA_Idx::Mesh const &src, Zone_Map z2r,
    int nparts, Decompose_Options const &opt) {
  int const pll = src.points.size(), ell = src.edges.size();
  int const fll = src.faces.size(), zll = src.zones.size();
  int const cll = src.corners.size(), sll = src.sides.size();
  int const all = src.iotas.size();

  if (nparts < 1)
    throw std::invalid_argument("build_decomposition: nparts must be positive");
  if (z2r.size() != static_cast<std::size_t>(zll))
    throw std::invalid_argument(
        "build_decomposition: the zone map is the wrong length");
  if (auto const why = not_serial(src))
    throw std::invalid_argument(
        "build_decomposition: the input is not a serial mesh; " + *why);

  auto const &zmask = src.zones.mask;
  auto const &cmask = src.corners.mask;
  auto const &smask = src.sides.mask;
  auto const &emask = src.edges.mask;
  auto const &fmask = src.faces.mask;
  auto const &amask = src.iotas.mask;
  for (int z = 0; z < zll; ++z)
    if (zmask[z] >= 1 &&
        (z2r[static_cast<std::size_t>(z)] < 0 ||
            z2r[static_cast<std::size_t>(z)] >= nparts))
      throw std::invalid_argument("build_decomposition: zone " +
          std::to_string(z) + " is assigned to part " +
          std::to_string(z2r[static_cast<std::size_t>(z)]) + ", outside [0, " +
          std::to_string(nparts) + ")");

  auto const c2z = host_index_map(*src.ds, "m:c>z");
  auto const c2p = host_index_map(*src.ds, "m:c>p");
  auto const s2z = host_index_map(*src.ds, "m:s>z");
  auto const s2f = host_index_map(*src.ds, "m:s>f");
  auto const s2e = host_index_map(*src.ds, "m:s>e");
  auto const s2p1 = host_index_map(*src.ds, "m:s>p1");
  auto const s2p2 = host_index_map(*src.ds, "m:s>p2");
  auto const a2z = host_index_map(*src.ds, "m:a>z");
  auto const e2p1 = host_index_map(*src.ds, "m:e>p1");
  auto const e2p2 = host_index_map(*src.ds, "m:e>p2");
  auto const f2z1 = host_index_map(*src.ds, "m:f>z1");
  auto const f2z2 = host_index_map(*src.ds, "m:f>z2");

  require_range("corner", "zone", c2z, cmask, zll);
  require_range("iota", "zone", a2z, amask, zll);
  require_range("side", "zone", s2z, smask, zll);
  require_range("side", "point", s2p1, smask, pll);
  require_range("side", "point", s2p2, smask, pll);
  require_range("side", "edge", s2e, smask, ell);
  require_range("side", "face", s2f, smask, fll);
  require_range("edge", "point", e2p1, emask, pll);
  require_range("edge", "point", e2p2, emask, pll);

  std::vector<int> const zrank = zone_ranks(src, z2r);
  auto rank_of_zone = [&zrank](
                          int z) { return zrank[static_cast<std::size_t>(z)]; };
  //! The rank of the zone that corner, side or iota `e` belongs to
  auto home = [&](char const *elem, int const e, int const z) {
    int const r = rank_of_zone(z);
    if (r < 0)
      throw std::invalid_argument(std::string("build_decomposition: ") + elem +
          ' ' + std::to_string(e) + " is in zone " + std::to_string(z) +
          ", which has mask 0");
    return r;
  };

  /* Locals.  Zones, corners, sides and iotas go where their zone goes; a
     point, edge or face is present wherever a side names it, which is every
     rank holding a zone that touches it. */
  Pairs zp, cp, sp, ap, pp, ep, fp;
  for (int z = 0; z < zll; ++z)
    if (zmask[z] != 0)
      zp.emplace_back(z, rank_of_zone(z));
  for (int c = 0; c < cll; ++c)
    if (cmask[c] != 0)
      cp.emplace_back(c, home("corner", c, c2z[static_cast<std::size_t>(c)]));
  for (int a = 0; a < all; ++a)
    if (amask[a] != 0)
      ap.emplace_back(a, home("iota", a, a2z[static_cast<std::size_t>(a)]));
  for (int s = 0; s < sll; ++s) {
    if (smask[s] == 0)
      continue;
    int const r = home("side", s, s2z[static_cast<std::size_t>(s)]);
    sp.emplace_back(s, r);
    pp.emplace_back(s2p1[static_cast<std::size_t>(s)], r);
    pp.emplace_back(s2p2[static_cast<std::size_t>(s)], r);
    ep.emplace_back(s2e[static_cast<std::size_t>(s)], r);
    fp.emplace_back(s2f[static_cast<std::size_t>(s)], r);
  }

  /* A point, edge or face that no side names would otherwise vanish from
     every rank, and a one-rank decomposition would stop reproducing its
     input.  Rank 0 holds the points and faces: nothing references them, so
     it costs no communication. */
  auto keep_unreferenced = [](Pairs &p, auto const &mask, int const n,
                               auto const &place) {
    std::vector<char> named(static_cast<std::size_t>(n), 0);
    for (auto const &[g, r] : p)
      named[static_cast<std::size_t>(g)] = 1;
    for (int g = 0; g < n; ++g)
      if (mask[g] != 0 && !named[static_cast<std::size_t>(g)])
        p.emplace_back(g, place(g));
  };
  auto const on_rank_0 = [](int) { return 0; };

  /* Such an edge goes where its endpoints are, because extract() renumbers
     `m:e>p1/p2` on the rank that holds the edge: the lowest rank holding
     both, or else the lowest holding either, which then takes the other. */
  bool sorted{false};
  std::size_t side_named{0};
  auto const with_its_points = [&](int const e) {
    if (!sorted) {
      sort_unique(pp);
      side_named = pp.size();
      sorted = true;
    }
    int const p1 = e2p1[static_cast<std::size_t>(e)];
    int const p2 = e2p2[static_cast<std::size_t>(e)];
    std::span<std::pair<int, int> const> const named{pp.data(), side_named};
    auto const on1 =
        std::ranges::equal_range(named, p1, {}, &std::pair<int, int>::first);
    auto const on2 =
        std::ranges::equal_range(named, p2, {}, &std::pair<int, int>::first);
    for (auto const &[g, r] : on1)
      if (std::ranges::binary_search(on2, r, {}, &std::pair<int, int>::second))
        return r;
    int const r = !on1.empty() ? on1.front().second
        : !on2.empty()         ? on2.front().second
                               : 0;
    pp.emplace_back(p1, r);
    pp.emplace_back(p2, r);
    return r;
  };
  keep_unreferenced(ep, emask, ell, with_its_points);
  keep_unreferenced(pp, src.points.mask, pll, on_rank_0);
  keep_unreferenced(fp, fmask, fll, on_rank_0);

  Decomposition d;
  d.nparts = nparts;
  d.z2r = std::move(z2r);
  d.opt = opt;

  struct Kind {
    Pairs *pairs;
    Entity_Layout *layout;
    int nglobal;
  };
  Kind const kinds[] = {{&pp, &d.points, pll}, {&ep, &d.edges, ell},
      {&fp, &d.faces, fll}, {&zp, &d.zones, zll}, {&cp, &d.corners, cll},
      {&sp, &d.sides, sll}, {&ap, &d.iotas, all}};
  for (Kind const &k : kinds) {
    sort_unique(*k.pairs);
    assign_owners(*k.pairs, k.nglobal, nparts, opt.owner_rule, k.layout->owner);
    to_csr(*k.pairs, nparts, k.layout->start, k.layout->gid);
    /* Nothing has ghosts until the next stage, and the empty CSR has to be
       well formed before then: the ghost search asks `local_index` whether a
       point or face is already here. */
    k.layout->gstart.assign(static_cast<std::size_t>(nparts) + 1, 0);
  }

  /* Ghost zones.  A cut face has a real zone on each side on different ranks,
     and each rank imports the other's; the point-adjacent depth widens that to
     every real zone sharing a point, which is a strict superset. */
  Pairs gz;
  switch (opt.ghosts) {
  case Ghost_Depth::NONE:
    break;
  case Ghost_Depth::FACE_ADJACENT:
    for (int f = 0; f < fll; ++f) {
      if (fmask[f] == 0)
        continue;
      int const z1 = f2z1[static_cast<std::size_t>(f)];
      int const z2 = f2z2[static_cast<std::size_t>(f)];
      if (z1 < 0 || z2 < 0 || z1 >= zll || z2 >= zll)
        continue;
      if (zmask[z1] < 1 || zmask[z2] < 1 ||
          rank_of_zone(z1) == rank_of_zone(z2))
        continue;
      gz.emplace_back(z2, rank_of_zone(z1));
      gz.emplace_back(z1, rank_of_zone(z2));
    }
    break;
  case Ghost_Depth::POINT_ADJACENT: {
    auto const &p2zs = src.ds->caccess_intrr("m:p>zs");
    for (int r = 0; r < nparts; ++r)
      for (int i = d.points.start[static_cast<std::size_t>(r)];
          i < d.points.start[static_cast<std::size_t>(r) + 1]; ++i)
        for (int const z : p2zs[d.points.gid[static_cast<std::size_t>(i)]])
          if (z >= 0 && z < zll && zmask[z] >= 1 && rank_of_zone(z) != r)
            gz.emplace_back(z, r);
    break;
  }
  }
  sort_unique(gz);

  /* Ghost sides and corners hang off the ghost zones: the whole side ring on
     every face this rank already holds, so that each (face, edge) still has
     its two sides, and one corner per point of the ghost zone that is local
     here, so that every imported side's `m:s>c1/c2` lands on something.

     Both conditions are "is it already here", so nothing is imported that
     names a point, edge or face this rank does not hold -- which is what lets
     there be no ghost points, edges or faces at all. */
  Zone_Elements const zone_sides{s2z, smask, zll};
  Zone_Elements const zone_corners{c2z, cmask, zll};
  Pairs gs, gc;
  for (auto const &[z, r] : gz) {
    for (int const s : zone_sides[z])
      if (d.faces.local_index(r, s2f[static_cast<std::size_t>(s)]) >= 0)
        gs.emplace_back(s, r);
    for (int const c : zone_corners[z])
      if (d.points.local_index(r, c2p[static_cast<std::size_t>(c)]) >= 0)
        gc.emplace_back(c, r);
  }
  sort_unique(gs);
  sort_unique(gc);

  to_csr(gz, nparts, d.zones.gstart, d.zones.ggid);
  to_csr(gs, nparts, d.sides.gstart, d.sides.ggid);
  to_csr(gc, nparts, d.corners.gstart, d.corners.ggid);

  for (Kind const &k : kinds)
    k.layout->index_holders();

  return d;
}

/* ------------------------------- extract --------------------------------- */

namespace {

//! Global index to this rank's local index, or -1
/*! A table over every global index when the rank's `n log n` lookups would
    cost at least as much as filling it, else a binary search over the rank's
    own sorted lists, so a whole decomposition stays O(N log N). */
class Renumber {
public:
  Renumber(Entity_Layout const &l, int pe) : l_{&l}, pe_{pe} {
    int const n = l.size(pe);
    auto const lookups =
        static_cast<long>(n) * std::bit_width(static_cast<unsigned>(n));
    if (n > 0 && lookups >= l.nglobal()) {
      table_.assign(static_cast<std::size_t>(l.nglobal()), -1);
      for (int i = 0; i < n; ++i)
        table_[static_cast<std::size_t>(l.global_index(pe, i))] = i;
    }
  }
  int operator[](int g) const {
    if (table_.empty())
      return l_->local_index(pe_, g);
    return (g >= 0 && g < static_cast<int>(table_.size()))
        ? table_[static_cast<std::size_t>(g)]
        : -1;
  }
  //! How many entities this rank holds, locals and ghosts together
  int size() const { return l_->size(pe_); }
  //! The global index of local index `i` on this rank
  int global(int i) const { return l_->global_index(pe_, i); }
  //! The same, but a map that fails to resolve is a bug rather than a value
  int require(int g, char const *what, int at) const {
    int const l = (*this)[g];
    if (l < 0)
      throw std::logic_error(std::string("extract: ") + what + " of " +
          std::to_string(at) + " names " + std::to_string(g) +
          ", which this rank does not hold");
    return l;
  }

private:
  Entity_Layout const *l_;
  int pe_;
  std::vector<int> table_;
};

//! Everything about one entity kind that does not involve its own maps
/*! Masks, comm types, the ghost records and the neighbor lists are the same
    shape of problem for all seven kinds; only whether the kind is duplicated
    on a cut or ghosted across one changes the answer. */
void fill_common(SOA_Idx::Entity const &se, SOA_Idx::Entity &de,
    Entity_Layout const &l, int pe, bool shared_kind, bool comm) {
  int const nl = l.local_size(pe), ng = l.ghost_local_size(pe);

  std::map<int, std::vector<int>> cpys, srcs;

  for (int i = 0; i < nl; ++i) {
    int const g = l.global_index(pe, i);
    int const owner = l.owner[static_cast<std::size_t>(g)];
    de.mask[static_cast<std::size_t>(i)] = se.mask[static_cast<std::size_t>(g)];

    if (shared_kind) {
      auto const on = l.holders[g];
      if (on.size() == 1)
        de.comm_type[static_cast<std::size_t>(i)] = SOA_Idx::Entity::INTERNAL;
      else if (owner == pe) {
        de.comm_type[static_cast<std::size_t>(i)] = SOA_Idx::Entity::SOURCE;
        for (int const r : on)
          if (r != pe)
            srcs[r].push_back(i);
      } else {
        de.comm_type[static_cast<std::size_t>(i)] = SOA_Idx::Entity::COPY;
        cpys[owner].push_back(i);
      }
    } else {
      /* A zone, corner or side is real on exactly one rank; it is a SOURCE
         only when somebody else keeps a ghost of it. */
      auto const shadows = comm ? l.ghost_holders[g] : std::span<int const>{};
      de.comm_type[static_cast<std::size_t>(i)] =
          shadows.empty() ? SOA_Idx::Entity::INTERNAL : SOA_Idx::Entity::SOURCE;
      for (int const r : shadows)
        srcs[r].push_back(i);
    }
  }

  for (int j = 0; j < ng; ++j) {
    int const i = nl + j;
    int const g = l.global_index(pe, i);
    int const owner = l.owner[static_cast<std::size_t>(g)];
    de.mask[static_cast<std::size_t>(i)] = 0;
    de.comm_type[static_cast<std::size_t>(i)] = SOA_Idx::Entity::GHOST;
    de.cpy_idx[static_cast<std::size_t>(j)] = i;
    de.src_pe[static_cast<std::size_t>(j)] = owner;
    de.src_idx[static_cast<std::size_t>(j)] = l.local_index(owner, g);
    /* `renumbering.cc` reads ghost_mask == 0 as "null ghost", so the owner's
       mask is the right thing to propagate. */
    de.ghost_mask[static_cast<std::size_t>(j)] =
        se.mask[static_cast<std::size_t>(g)];
    if (comm)
      cpys[owner].push_back(i);
  }

  /* One Neighbor per rank, never two: `Comm_MPI` matches a message by (pe,
     tag), so a second entry for the same rank would pair with the wrong
     receive.  Both sides built their list in ascending global order, which
     makes the correspondence positional without anything being exchanged. */
  auto to_neighbors = [](std::map<int, std::vector<int>> &m) {
    Comm::Neighbors n;
    n.reserve(m.size());
    for (auto &[rank, elements] : m)
      n.push_back(Comm::Neighbor{rank, std::move(elements)});
    return n;
  };
  de.myCpys = to_neighbors(cpys);
  de.mySrcs = to_neighbors(srcs);
}

//! Carry `src`'s subsets through, dropping what this rank does not hold
void filter_subsets(
    SOA_Idx::Entity const &se, SOA_Idx::Entity &de, Renumber const &g2l) {
  de.subsets.clear();
  for (auto const &s : se.subsets) {
    SOA_Idx::Entity::Subset out;
    out.name = s.name;
    /* Sorting by the new index is what keeps the subset's own locals ahead of
       its ghosts, which is what `lsize` means.  On a serial input, where no
       subset has a ghost in it, this leaves the order alone. */
    std::vector<std::pair<int, short>> kept;
    for (std::size_t i = 0; i < s.elements.size(); ++i) {
      int const l = g2l[s.elements[i]];
      if (l >= 0)
        kept.emplace_back(l, i < s.mask.size() ? s.mask[i] : short{1});
    }
    std::ranges::sort(kept);
    for (auto const &[l, m] : kept) {
      out.elements.push_back(l);
      out.mask.push_back(m);
    }
    out.lsize = static_cast<int>(std::ranges::count_if(
        out.elements, [&de](int l) { return l < de.local_size(); }));
    de.subsets.push_back(std::move(out));
  }
}

} // namespace

void extract(SOA_Idx::Mesh const &src, Decomposition const &d, int pe,
    SOA_Idx::Mesh &dst) {
  if (pe < 0 || pe >= d.nparts)
    throw std::out_of_range("extract: rank " + std::to_string(pe) +
        " is not one of the " + std::to_string(d.nparts) + " parts");

  dst.ivtag = src.ivtag;
  dst.version_header = src.version_header;
  dst.mype = pe;
  dst.numpe = d.nparts;
  dst.geo = src.geo;
  dst.dump_iotas = src.dump_iotas;

  /* `resize` is virtual and sizes the stored maps as well as the masks, so
     nothing below may run before all seven have been sized. */
  struct Kind {
    SOA_Idx::Entity const *se;
    SOA_Idx::Entity *de;
    Entity_Layout const *layout;
    bool shared;
  };
  Kind const kinds[] = {{&src.points, &dst.points, &d.points, true},
      {&src.edges, &dst.edges, &d.edges, true},
      {&src.faces, &dst.faces, &d.faces, true},
      {&src.zones, &dst.zones, &d.zones, false},
      {&src.corners, &dst.corners, &d.corners, false},
      {&src.sides, &dst.sides, &d.sides, false},
      {&src.iotas, &dst.iotas, &d.iotas, false}};
  for (Kind const &k : kinds) {
    int const nl = k.layout->local_size(pe),
              ng = k.layout->ghost_local_size(pe);
    k.de->resize(nl, nl + ng, ng);
  }
  for (Kind const &k : kinds)
    fill_common(*k.se, *k.de, *k.layout, pe, k.shared,
        k.shared || d.opt.ghost_entity_comm);

  Renumber const p{d.points, pe};
  Renumber const e{d.edges, pe};
  Renumber const f{d.faces, pe};
  Renumber const z{d.zones, pe};
  Renumber const c{d.corners, pe};
  Renumber const s{d.sides, pe};
  Renumber const a{d.iotas, pe};

  /* Every loop below walks this rank's entities and looks each one up in the
     serial mesh, not the other way round, so that extracting one rank costs
     the size of that rank and not the size of the whole mesh. */

  //! Copy `name` from `src`, renumbering each entry through `to`
  auto remap = [&](char const *name, Renumber const &from, Renumber const &to,
                   char const *what) {
    auto const in = host_index_map(*src.ds, name);
    std::vector<int> out(static_cast<std::size_t>(from.size()));
    for (int l = 0; l < from.size(); ++l) {
      int const g = from.global(l);
      out[static_cast<std::size_t>(l)] =
          to.require(in[static_cast<std::size_t>(g)], what, g);
    }
    assign_index_map(*dst.ds, name, out);
  };

  {
    auto const &in = src.ds->caccess_vec3v("pcoord");
    auto &out = dst.ds->access_vec3v("pcoord");
    for (int l = 0; l < p.size(); ++l)
      out[static_cast<std::size_t>(l)] =
          in[static_cast<std::size_t>(p.global(l))];
  }

  remap("m:e>p1", e, p, "m:e>p1");
  remap("m:e>p2", e, p, "m:e>p2");

  /* `m:f>z1/z2` is the one map allowed to dangle: -1 means "no zone on that
     side of this face", which is what a cut face looks like when there is no
     ghost layer to resolve it to.  Which of the two was z1 is preserved. */
  for (char const *name : {"m:f>z1", "m:f>z2"}) {
    auto const in = host_index_map(*src.ds, name);
    std::vector<int> out(static_cast<std::size_t>(f.size()));
    for (int l = 0; l < f.size(); ++l)
      out[static_cast<std::size_t>(l)] =
          z[in[static_cast<std::size_t>(f.global(l))]];
    assign_index_map(*dst.ds, name, out);
  }

  remap("m:c>p", c, p, "m:c>p");
  remap("m:c>z", c, z, "m:c>z");

  remap("m:s>z", s, z, "m:s>z");
  remap("m:s>f", s, f, "m:s>f");
  remap("m:s>e", s, e, "m:s>e");
  remap("m:s>p1", s, p, "m:s>p1");
  remap("m:s>p2", s, p, "m:s>p2");
  remap("m:s>c1", s, c, "m:s>c1");
  remap("m:s>c2", s, c, "m:s>c2");

  /* The side-to-side maps are the only ones that can leave this rank.  A
     partner that is not here becomes -1, the mesh format's "no partner", as
     a ghost side's `m:s>s5` does when it is on a face of the ghost zone we
     did not import; every `Auditor::connectivity` check on s5 gates on
     `usable()`, which a ghost side fails.  `m:s>s3` and `s4` stay on one
     (zone, face) ring, which is imported whole, so they always resolve.
     `m:s>s2` resolves unless the ghosts are `Ghost_Depth::NONE`; then a cut
     side names itself: `calc_face_area` reads `side_type(s2)` unchecked and
     counts a side only if `s <= s2`. */
  for (char const *name : {"m:s>s2", "m:s>s3", "m:s>s4", "m:s>s5"}) {
    bool const is_s2 = std::string_view{name} == "m:s>s2";
    auto const in = host_index_map(*src.ds, name);
    std::vector<int> out(static_cast<std::size_t>(s.size()));
    for (int l = 0; l < s.size(); ++l) {
      int const gp = in[static_cast<std::size_t>(s.global(l))];
      int const partner = (gp >= 0) ? s[gp] : -1;
      out[static_cast<std::size_t>(l)] =
          (partner >= 0) ? partner : (is_s2 ? l : -1);
    }
    assign_index_map(*dst.ds, name, out);
  }

  if (src.iotas.size() > 0) {
    remap("m:a>z", a, z, "m:a>z");
    remap("m:a>f", a, f, "m:a>f");
    remap("m:a>p", a, p, "m:a>p");
    remap("m:a>e", a, e, "m:a>e");
    remap("m:a>s", a, s, "m:a>s");
  }

  if (d.opt.split_subsets) {
    filter_subsets(src.points, dst.points, p);
    filter_subsets(src.edges, dst.edges, e);
    filter_subsets(src.faces, dst.faces, f);
    filter_subsets(src.zones, dst.zones, z);
    filter_subsets(src.corners, dst.corners, c);
    filter_subsets(src.sides, dst.sides, s);
    filter_subsets(src.iotas, dst.iotas, a);
  }
}

} // namespace Part
} // namespace Ume
