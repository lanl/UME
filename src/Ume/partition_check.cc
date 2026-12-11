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
  \file Ume/partition_check.cc
*/

#include "Ume/partition_check.hh"
#include "Ume/CSR.hh"
#include "Ume/Decompose.hh"
#include "Ume/index_map.hh"
#include "Ume/mesh_audit.hh"
#include <algorithm>
#include <array>
#include <ostream>
#include <set>
#include <string>
#include <vector>

namespace Ume {
namespace Part {

using SOA_Idx::Entity;
using SOA_Idx::Mesh;

namespace {

using VEC3V = DS_Types::VEC3V_T;
using Coord = DS_Types::VEC3_T;

//! The coordinates an entity is built on, sorted and deduplicated
using Point_Set = std::vector<Coord>;

Entity const &entity(Mesh const &m, int const k) {
  return *entities(m)[static_cast<std::size_t>(k)];
}

Comm::Neighbors const &neighbors_of(Entity const &e, bool const copies) {
  return copies ? e.myCpys : e.mySrcs;
}

//! A total order on coordinates, so a point set can be sorted and compared
/*! Exact by design; see the header. */
bool coord_less(Coord const &a, Coord const &b) {
  for (std::size_t k = 0; k < 3; ++k) {
    if (a[k] < b[k])
      return true;
    if (b[k] < a[k])
      return false;
  }
  return false;
}

bool set_less(Point_Set const &a, Point_Set const &b) {
  return std::lexicographical_compare(
      a.begin(), a.end(), b.begin(), b.end(), coord_less);
}

//! Is every coordinate of `part` also in `whole`?  Both must be sorted.
bool contains(Point_Set const &whole, Point_Set const &part) {
  return std::includes(
      whole.begin(), whole.end(), part.begin(), part.end(), coord_less);
}

std::ostream &operator<<(std::ostream &os, Point_Set const &s) {
  os << '{';
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (i == 3 && s.size() > 4) {
      os << " ... (" << s.size() << " points)";
      break;
    }
    os << (i ? " " : "") << s[i];
  }
  return os << '}';
}

//! What identifies one entity: its own points, then its container's
/*! Own points alone are ambiguous for corners and sides (see `operator()`).
    Components are compared separately, so a ghost's container can be
    compared by containment while its own points must match exactly. */
using Signature = std::vector<Point_Set>;

bool sig_less(Signature const &a, Signature const &b) {
  return std::lexicographical_compare(
      a.begin(), a.end(), b.begin(), b.end(), set_less);
}

std::ostream &operator<<(std::ostream &os, Signature const &s) {
  for (std::size_t i = 0; i < s.size(); ++i)
    os << (i ? " in " : "") << s[i];
  return os;
}

/*! What identifies an entity of one mesh, in terms that another mesh holding
    the same entity will agree with.  See the header for why this is
    coordinates and not derived geometry. */
class Identity {
public:
  explicit Identity(Mesh const &m);

  //! The signature of entity `i` of `kind`, or empty if a map is out of range
  /*! An empty answer means "cannot say".  Callers skip the comparison: an
      out-of-range map is `mesh_audit`'s finding to report, not this file's. */
  Signature operator()(int kind, int i) const;

private:
  //! The distinct points of the real sides on face `f`
  Point_Set face_points(int f) const;
  //! The distinct points of the corners of zone `z`
  Point_Set zone_points(int z) const;

  VEC3V const *pc_;
  std::span<int const> e2p1_, e2p2_, c2p_, c2z_, s2p1_, s2p2_, s2z_, s2f_, a2p_,
      a2z_;
  std::vector<short> const *smask_;
  std::array<int, NKINDS> n_;
  //! face -> the real sides on it, and zone -> its corners
  CSR fsides_, zcorners_;
};

//! Group `key[i]` -> `i` over `nkeys` keys, for `i` in `[0, n)`
/*! An out-of-range key is dropped: that is `mesh_audit`'s finding, not this
    file's. */
template <class Keep>
CSR group_by(std::span<int const> const key, int const n, int const nkeys,
    Keep const &keep) {
  return build_csr(
      nkeys, n,
      [&key](int const i) { return key[static_cast<std::size_t>(i)]; }, keep);
}

Identity::Identity(Mesh const &m)
    : pc_{&m.ds->caccess_vec3v("pcoord")},
      e2p1_{host_index_map(*m.ds, "m:e>p1")},
      e2p2_{host_index_map(*m.ds, "m:e>p2")},
      c2p_{host_index_map(*m.ds, "m:c>p")},
      c2z_{host_index_map(*m.ds, "m:c>z")},
      s2p1_{host_index_map(*m.ds, "m:s>p1")},
      s2p2_{host_index_map(*m.ds, "m:s>p2")},
      s2z_{host_index_map(*m.ds, "m:s>z")},
      s2f_{host_index_map(*m.ds, "m:s>f")},
      a2p_{m.iotas.size() > 0 ? host_index_map(*m.ds, "m:a>p")
                              : std::span<int const>{}},
      a2z_{m.iotas.size() > 0 ? host_index_map(*m.ds, "m:a>z")
                              : std::span<int const>{}},
      smask_{&m.sides.mask} {
  for (int k = 0; k < NKINDS; ++k)
    n_[static_cast<std::size_t>(k)] = entity(m, k).size();

  /* A face is identified by the ring of real sides on it.  One zone's ring
     spans every edge of the face, so a rank that holds either zone gets the
     same answer -- and so does the serial mesh, where both rings are present
     and their union is the same set of points.  Phantom sides are left out
     for the same reason on every mesh, so they cancel. */
  fsides_ = group_by(s2f_, n_[SIDE], n_[FACE], [this](int const s) {
    return (*smask_)[static_cast<std::size_t>(s)] >= 1;
  });

  /* Ghost corners are kept: they are how a ghost zone is identified at all. */
  zcorners_ = group_by(c2z_, n_[CORNER], n_[ZONE], Keep_All{});
}

//! Put a point set in the canonical form the comparisons assume
void canonicalize(Point_Set &s) {
  std::sort(s.begin(), s.end(), coord_less);
  s.erase(std::unique(s.begin(), s.end()), s.end());
}

Point_Set Identity::face_points(int const f) const {
  Point_Set out;
  if (f < 0 || f >= n_[FACE])
    return out;
  for (int const side : fsides_[f]) {
    auto const s = static_cast<std::size_t>(side);
    int const p[2] = {s2p1_[s], s2p2_[s]};
    for (int const q : p) {
      if (q < 0 || q >= n_[POINT])
        return Point_Set{};
      out.push_back((*pc_)[static_cast<std::size_t>(q)]);
    }
  }
  canonicalize(out);
  return out;
}

Point_Set Identity::zone_points(int const z) const {
  Point_Set out;
  if (z < 0 || z >= n_[ZONE])
    return out;
  for (int const c : zcorners_[z]) {
    int const q = c2p_[static_cast<std::size_t>(c)];
    if (q < 0 || q >= n_[POINT])
      return Point_Set{};
    out.push_back((*pc_)[static_cast<std::size_t>(q)]);
  }
  canonicalize(out);
  return out;
}

Signature Identity::operator()(int const kind, int const i) const {
  if (i < 0 || i >= n_[static_cast<std::size_t>(kind)])
    return Signature{};

  auto at = [i](std::span<int const> const v) {
    return v[static_cast<std::size_t>(i)];
  };
  Point_Set own;
  bool ok{true};
  auto add = [&](int const p) {
    if (p < 0 || p >= n_[POINT])
      ok = false;
    else
      own.push_back((*pc_)[static_cast<std::size_t>(p)]);
  };

  Signature sig;
  switch (kind) {
  case POINT:
    add(i);
    break;
  case EDGE:
    add(at(e2p1_));
    add(at(e2p2_));
    break;
  case FACE:
    own = face_points(i);
    break;
  case ZONE:
    own = zone_points(i);
    break;
  case CORNER:
    /* Two ghost zones meeting at a local point give that point two ghost
       corners, so the zone is part of the answer to "which corner". */
    add(at(c2p_));
    sig.push_back(zone_points(at(c2z_)));
    break;
  case SIDE:
    /* Likewise two sides of one zone on either side of an edge: same two
       endpoints, different faces. */
    add(at(s2p1_));
    add(at(s2p2_));
    sig.push_back(face_points(at(s2f_)));
    sig.push_back(zone_points(at(s2z_)));
    break;
  default: // IOTA
    if (a2p_.empty() || a2z_.empty())
      ok = false;
    else {
      add(at(a2p_));
      sig.push_back(zone_points(at(a2z_)));
    }
    break;
  }

  canonicalize(own);
  sig.insert(sig.begin(), std::move(own));
  if (!ok ||
      std::ranges::any_of(sig, [](Point_Set const &s) { return s.empty(); }))
    return Signature{};
  return sig;
}

/*! Accumulates problems for one named check, printing at most
    `Check_Options::max_reports` of them. */
class Checker {
public:
  Checker(Mesh const *serial, std::span<Mesh const *const> ranks,
      std::ostream &os, Check_Options const &opts,
      Decomposition const *d = nullptr);

  Check_Result run();
  //! What `check_decomposition` runs
  Check_Result run_against_decomposition();

private:
  void start(char const *const name) {
    finish();
    name_ = name;
    hits_ = 0;
    res_.checks += 1;
  }
  void finish() {
    if (name_ == nullptr)
      return;
    if (hits_ > 0) {
      res_.failed_checks += 1;
      if (hits_ > opt_.max_reports)
        os_ << "  [" << name_ << "] ... and " << hits_ - opt_.max_reports
            << " more\n";
    }
    name_ = nullptr;
  }
  //! Report one problem; the caller streams the detail and a newline
  std::ostream &bad() {
    hits_ += 1;
    res_.problems += 1;
    if (hits_ > opt_.max_reports)
      return null_;
    return os_ << "  [" << name_ << "] ";
  }
  bool enough() const { return hits_ > opt_.max_reports; }

  //! `rank 2 face 17`, the way every message here names an entity
  static std::ostream &where(
      std::ostream &os, int const r, int const k, int const i) {
    return os << "rank " << r << ' ' << kind_name(k) << ' ' << i;
  }
  static char const *kname(int const k) { return kind_name(k); }

  static constexpr bool in(int const i, int const n) { return i >= 0 && i < n; }
  //! Is `i` of `kind` a ghost on rank `r`?
  bool is_ghost(int const r, int const k, int const i) const {
    return i >= entity(*ranks_[static_cast<std::size_t>(r)], k).local_size();
  }

  //! The `mySrcs`/`myCpys` entry on `pe` that answers one on `r`, or nullptr
  Comm::Neighbor const *counterpart(
      int const r, int const pe, int const k, bool const copies) const;

  //! Call `fn(r, k, pe, j, li, lo)` for each paired position of each copy
  //! list on rank `r` that `check_neighbors` accepts, until `enough()`
  template <class Fn> void for_each_pair(Fn const &fn);

  bool lengths_ok();
  bool ranks_line_up();
  void check_neighbors();
  void check_pairing();
  void check_ghosts();
  void check_reassembly();

  bool sizes_match();
  void check_ghost_sets();
  void check_maps();
  void check_ghost_records();
  void check_pairing_by_index();

  //! Compare two instances of what should be one entity
  /*! `ghost` says the first is an imported fragment, compared by containment
      (see the header).  An unidentifiable entity passes; `mesh_audit` is
      where that gets reported. */
  static bool agree(Signature const &a, Signature const &b, bool const ghost) {
    if (a.empty() || b.empty() || a.size() != b.size())
      return true;
    for (std::size_t i = 0; i < a.size(); ++i)
      if (ghost ? !contains(b[i], a[i]) : a[i] != b[i])
        return false;
    return true;
  }

  Mesh const *serial_;
  std::span<Mesh const *const> ranks_;
  std::ostream &os_;
  Check_Options opt_;
  Check_Result res_;
  char const *name_{nullptr};
  int hits_{0};
  std::ostream null_{nullptr};
  int const n_;
  std::vector<Identity> id_;
  Decomposition const *d_;
};

Checker::Checker(Mesh const *const serial,
    std::span<Mesh const *const> const ranks, std::ostream &os,
    Check_Options const &opts, Decomposition const *const d)
    : serial_{serial}, ranks_{ranks}, os_{os}, opt_{opts},
      n_{static_cast<int>(ranks.size())}, d_{d} {}

Comm::Neighbor const *Checker::counterpart(
    int const r, int const pe, int const k, bool const copies) const {
  /* A copy list on r is answered by a source list on pe, and vice versa. */
  Comm::Neighbors const &other =
      neighbors_of(entity(*ranks_[static_cast<std::size_t>(pe)], k), !copies);
  Comm::Neighbor const *found{nullptr};
  for (Comm::Neighbor const &nbr : other) {
    if (nbr.pe != r)
      continue;
    if (found != nullptr)
      return nullptr; // ambiguous; check_neighbors() reports it
    found = &nbr;
  }
  return found;
}

/*! Every check indexes the stored arrays of every mesh by entity, so they
    have to have their lengths first; see `SOA_Idx::array_length_problems`. */
bool Checker::lengths_ok() {
  start("every mesh's arrays have their lengths");
  if (serial_ != nullptr)
    for (std::string const &p : SOA_Idx::array_length_problems(*serial_))
      bad() << "the serial mesh: " << p << '\n';
  for (int r = 0; r < n_; ++r)
    for (std::string const &p :
        SOA_Idx::array_length_problems(*ranks_[static_cast<std::size_t>(r)]))
      bad() << "rank " << r << ": " << p << '\n';
  bool const ok = hits_ == 0;
  finish();
  return ok;
}

bool Checker::ranks_line_up() {
  start("the ranks are a complete set");
  if (ranks_.empty()) {
    bad() << "no partitions were given\n";
    finish();
    return false;
  }
  for (int r = 0; r < n_; ++r) {
    Mesh const &m = *ranks_[static_cast<std::size_t>(r)];
    if (m.mype != r)
      bad() << "the mesh at position " << r << " says it is rank " << m.mype
            << '\n';
    if (m.numpe != n_)
      bad() << "rank " << r << " says there are " << m.numpe << " ranks, but "
            << n_ << " were given\n";
  }
  bool const ok = hits_ == 0;
  finish();
  return ok;
}

void Checker::check_neighbors() {
  start("neighbor lists pair up");
  for (int r = 0; r < n_ && !enough(); ++r)
    for (int k = 0; k < NKINDS && !enough(); ++k) {
      Entity const &e = entity(*ranks_[static_cast<std::size_t>(r)], k);
      for (bool const copies : {true, false}) {
        char const *const which = copies ? "myCpys" : "mySrcs";
        std::set<int> seen;
        for (Comm::Neighbor const &nbr : neighbors_of(e, copies)) {
          if (enough())
            break;
          if (!in(nbr.pe, n_) || nbr.pe == r) {
            bad() << "rank " << r << ' ' << kname(k) << ' ' << which
                  << " names rank " << nbr.pe << '\n';
            continue;
          }
          /* Two entries for one rank would post two sends with the same tag,
             and `Comm_MPI` matches a receive on (pe, tag) alone. */
          if (!seen.insert(nbr.pe).second) {
            bad() << "rank " << r << ' ' << kname(k) << ' ' << which
                  << " has two entries for rank " << nbr.pe << '\n';
            continue;
          }
          Comm::Neighbor const *const other = counterpart(r, nbr.pe, k, copies);
          if (other == nullptr) {
            bad() << "rank " << r << ' ' << kname(k) << ' ' << which
                  << " with rank " << nbr.pe << " has no unique counterpart in "
                  << (copies ? "mySrcs" : "myCpys") << " there\n";
          } else if (other->elements.size() != nbr.elements.size()) {
            bad() << "rank " << r << ' ' << kname(k) << ' ' << which
                  << " with rank " << nbr.pe << " has " << nbr.elements.size()
                  << " elements, its counterpart there has "
                  << other->elements.size() << '\n';
          }
        }
      }
    }
  finish();
}

template <class Fn> void Checker::for_each_pair(Fn const &fn) {
  /* Walking from the copy side visits each pair once.  `check_neighbors` has
     already established the pairing, so anything it rejected is skipped here
     rather than reported twice. */
  for (int r = 0; r < n_ && !enough(); ++r)
    for (int k = 0; k < NKINDS && !enough(); ++k) {
      Entity const &e = entity(*ranks_[static_cast<std::size_t>(r)], k);
      for (Comm::Neighbor const &nbr : e.myCpys) {
        if (enough())
          break;
        if (!in(nbr.pe, n_) || nbr.pe == r)
          continue;
        Comm::Neighbor const *const other = counterpart(r, nbr.pe, k, true);
        if (other == nullptr || other->elements.size() != nbr.elements.size())
          continue;
        Entity const &oe = entity(*ranks_[static_cast<std::size_t>(nbr.pe)], k);
        for (std::size_t j = 0; j < nbr.elements.size() && !enough(); ++j) {
          int const li = nbr.elements[j], lo = other->elements[j];
          if (in(li, e.size()) && in(lo, oe.size()))
            fn(r, k, nbr.pe, j, li, lo);
        }
      }
    }
}

void Checker::check_pairing() {
  start("copies and sources agree on the comm type");
  for_each_pair([this](int const r, int const k, int const pe, std::size_t,
                    int const li, int const lo) {
    int const t = entity(*ranks_[static_cast<std::size_t>(r)], k)
                      .comm_type[static_cast<std::size_t>(li)];
    if (t != Entity::COPY && t != Entity::GHOST)
      where(bad(), r, k, li) << " is a copy of rank " << pe
                             << " but its comm type is " << t << '\n';
    /* Feeding a ghost does not make an entity a SOURCE: a rank that only
       ghosts its neighbors leaves its own entities INTERNAL.  What is never
       right is for a source to be somebody's copy. */
    int const ot = entity(*ranks_[static_cast<std::size_t>(pe)], k)
                       .comm_type[static_cast<std::size_t>(lo)];
    bool const ghosting = t == Entity::GHOST;
    if (ghosting ? (ot == Entity::COPY || ot == Entity::GHOST)
                 : ot != Entity::SOURCE)
      where(bad(), pe, k, lo) << " sources a copy on rank " << r
                              << " but its comm type is " << ot << '\n';
  });

  start("paired copies and sources are the same entity");
  for_each_pair([this](int const r, int const k, int const pe,
                    std::size_t const j, int const li, int const lo) {
    Signature const a = id_[static_cast<std::size_t>(r)](k, li);
    Signature const b = id_[static_cast<std::size_t>(pe)](k, lo);
    if (!agree(a, b, is_ghost(r, k, li)))
      where(bad(), r, k, li)
          << ' ' << a << " is element " << j << " of its copy list for "
          << "rank " << pe << ", which offers " << kname(k) << ' ' << lo << ' '
          << b << '\n';
  });
  finish();
}

void Checker::check_ghosts() {
  /* "Local" rather than "real": a ghosted boundary zone brings its phantom
     corners with it, so a source may carry a negative mask.  What it may not
     be is itself a ghost. */
  start("ghost sources are the same entity, local, on the source rank");
  for (int r = 0; r < n_ && !enough(); ++r)
    for (int k = 0; k < NKINDS && !enough(); ++k) {
      Entity const &e = entity(*ranks_[static_cast<std::size_t>(r)], k);
      int const nl = e.local_size(), ng = e.ghost_local_size();

      /* The reference meshes put the shared points, edges and faces in the
         same arrays, so the ghosts are a subset of the records; find them by
         what they name.  Every ghost slot must be named exactly once, and in
         index order. */
      std::vector<std::size_t> rec;
      rec.reserve(static_cast<std::size_t>(ng));
      for (std::size_t i = 0; i < e.cpy_idx.size(); ++i)
        if (e.cpy_idx[i] >= nl)
          rec.push_back(i);
      if (static_cast<int>(rec.size()) != ng) {
        bad() << "rank " << r << " has " << rec.size()
              << " copy records naming a ghost slot, for " << ng << ' '
              << kname(k) << " ghosts\n";
        continue;
      }
      for (int g = 0; g < ng && !enough(); ++g) {
        auto const ug = rec[static_cast<std::size_t>(g)];
        int const l = nl + g;
        if (e.cpy_idx[ug] != l) {
          where(bad(), r, k, l)
              << " is ghost " << g << ", but cpy_idx says " << e.cpy_idx[ug]
              << "; ghosts are the tail of the index range, in order\n";
          continue;
        }
        int const pe = e.src_pe[ug], si = e.src_idx[ug];
        if (!in(pe, n_) || pe == r) {
          where(bad(), r, k, l) << " has source rank " << pe << '\n';
          continue;
        }
        Entity const &oe = entity(*ranks_[static_cast<std::size_t>(pe)], k);
        if (!in(si, oe.local_size())) {
          where(bad(), r, k, l)
              << " has source index " << si << " on rank " << pe
              << ", outside its real range [0, " << oe.local_size() << ")\n";
          continue;
        }
        /* As in `check_pairing`, the source may be INTERNAL, but not a copy. */
        int const t = oe.comm_type[static_cast<std::size_t>(si)];
        if (t == Entity::COPY || t == Entity::GHOST)
          where(bad(), r, k, l)
              << " is sourced by " << kname(k) << ' ' << si << " on rank " << pe
              << ", whose comm type is " << t << '\n';
        /* `ghost_mask` is not a copy of the source's mask: `renumbering.cc`
           only asks whether it is zero ("null ghost"), and the reference
           meshes write 1 whatever the source was. */
        if ((e.ghost_mask[ug] == 0) !=
            (oe.mask[static_cast<std::size_t>(si)] == 0))
          where(bad(), r, k, l)
              << " has ghost_mask " << e.ghost_mask[ug]
              << ", but its source on rank " << pe << " has mask "
              << oe.mask[static_cast<std::size_t>(si)] << '\n';
        Signature const a = id_[static_cast<std::size_t>(r)](k, l);
        Signature const b = id_[static_cast<std::size_t>(pe)](k, si);
        if (!agree(a, b, true))
          where(bad(), r, k, l)
              << ' ' << a << " is sourced by " << kname(k) << ' ' << si
              << " on rank " << pe << ", which is " << b << '\n';
      }
    }
  finish();
}

void Checker::check_reassembly() {
  Identity const whole{*serial_};

  /* An entity is counted on the one rank that is authoritative for it: the
     SOURCE of a shared point, the owner of a ghosted zone.  Every other
     instance is a COPY or a GHOST, so the rule is the same for both
     mechanisms and needs no per-kind special casing. */
  auto authoritative = [](Entity const &e, int const i) {
    int const t = e.comm_type[static_cast<std::size_t>(i)];
    return t != Entity::COPY && t != Entity::GHOST;
  };

  start("every entity is accounted for exactly once");
  std::array<std::vector<Signature>, NKINDS> found;
  for (int k = 0; k < NKINDS; ++k) {
    long total{0};
    for (int r = 0; r < n_; ++r) {
      Entity const &e = entity(*ranks_[static_cast<std::size_t>(r)], k);
      for (int i = 0; i < e.size(); ++i)
        if (authoritative(e, i)) {
          total += 1;
          found[static_cast<std::size_t>(k)].push_back(
              id_[static_cast<std::size_t>(r)](k, i));
        }
    }
    long const want = entity(*serial_, k).size();
    if (total != want)
      bad() << "the ranks hold " << total << ' ' << kname(k)
            << "s between them, the serial mesh has " << want << '\n';
  }

  /* Counting right is not the same as covering right: a partition that drops
     one zone and duplicates another has the same total. */
  start("the ranks cover the serial mesh");
  for (int k = 0; k < NKINDS && !enough(); ++k) {
    std::vector<Signature> want;
    Entity const &se = entity(*serial_, k);
    want.reserve(static_cast<std::size_t>(se.size()));
    for (int i = 0; i < se.size(); ++i)
      want.push_back(whole(k, i));

    std::vector<Signature> &have = found[static_cast<std::size_t>(k)];
    std::sort(have.begin(), have.end(), sig_less);
    std::sort(want.begin(), want.end(), sig_less);

    /* Walk the two sorted lists together: what is in one and not the other is
       an entity that got lost, or one that got counted twice. */
    std::size_t i{0}, j{0};
    while ((i < have.size() || j < want.size()) && !enough()) {
      if (j == want.size() || (i < have.size() && sig_less(have[i], want[j]))) {
        bad() << "the ranks hold a " << kname(k) << ' ' << have[i]
              << " that the serial mesh does not\n";
        ++i;
      } else if (i == have.size() || sig_less(want[j], have[i])) {
        bad() << "no rank holds the " << kname(k) << ' ' << want[j]
              << " of the serial mesh\n";
        ++j;
      } else {
        ++i;
        ++j;
      }
    }
  }
  finish();
}

//! Where a map's serial target may be missing from the rank, and what then
enum class Absent {
  //! Nowhere
  FAILS,
  //! -1, without ghosts or on a face no serial side names
  NO_ZONE,
  //! The side itself, without ghosts
  ITSELF,
  //! -1, on a ghost side whose partner's face is not on the rank
  NO_PARTNER
};

//! One stored map: whose it is, what it names, and its rule for `Absent`
struct Map_Rule {
  int kind;
  char const *name;
  int target;
  Absent absent;
};

/*! Every stored map.  Where `extract` cannot resolve one it writes -1 (the
    side itself for `m:s>s2`), and the import rule says where that may
    happen: every zone across a face a rank holds is there, real or ghost,
    unless there are no ghosts, so `m:f>z1/z2` and `m:s>s2` resolve; a
    (zone, face) ring of sides is imported whole, so `m:s>s3/s4` resolve;
    and a ghost zone's sides come only on faces the rank holds, so a ghost
    side's `m:s>s5` partner is missing exactly when its face is. */
constexpr Map_Rule MAPS[]{{EDGE, "m:e>p1", POINT, Absent::FAILS},
    {EDGE, "m:e>p2", POINT, Absent::FAILS},
    {FACE, "m:f>z1", ZONE, Absent::NO_ZONE},
    {FACE, "m:f>z2", ZONE, Absent::NO_ZONE},
    {CORNER, "m:c>p", POINT, Absent::FAILS},
    {CORNER, "m:c>z", ZONE, Absent::FAILS},
    {SIDE, "m:s>z", ZONE, Absent::FAILS}, {SIDE, "m:s>f", FACE, Absent::FAILS},
    {SIDE, "m:s>e", EDGE, Absent::FAILS},
    {SIDE, "m:s>p1", POINT, Absent::FAILS},
    {SIDE, "m:s>p2", POINT, Absent::FAILS},
    {SIDE, "m:s>c1", CORNER, Absent::FAILS},
    {SIDE, "m:s>c2", CORNER, Absent::FAILS},
    {SIDE, "m:s>s2", SIDE, Absent::ITSELF},
    {SIDE, "m:s>s3", SIDE, Absent::FAILS},
    {SIDE, "m:s>s4", SIDE, Absent::FAILS},
    {SIDE, "m:s>s5", SIDE, Absent::NO_PARTNER},
    {IOTA, "m:a>z", ZONE, Absent::FAILS}, {IOTA, "m:a>f", FACE, Absent::FAILS},
    {IOTA, "m:a>p", POINT, Absent::FAILS}, {IOTA, "m:a>e", EDGE, Absent::FAILS},
    {IOTA, "m:a>s", SIDE, Absent::FAILS}};

bool Checker::sizes_match() {
  start("the ranks are the decomposition's");
  if (d_->nparts != n_)
    bad() << "the decomposition has " << d_->nparts << " parts, but " << n_
          << " ranks were given\n";
  else
    for (int k = 0; k < NKINDS; ++k) {
      Entity_Layout const &l = *d_->layouts()[static_cast<std::size_t>(k)];
      if (entity(*serial_, k).size() != l.nglobal())
        bad() << "the serial mesh has " << entity(*serial_, k).size() << ' '
              << kname(k) << "s, the decomposition " << l.nglobal() << '\n';
      for (int r = 0; r < n_; ++r) {
        Entity const &e = entity(*ranks_[static_cast<std::size_t>(r)], k);
        if (e.local_size() != l.local_size(r) ||
            e.ghost_local_size() != l.ghost_local_size(r))
          bad() << "rank " << r << " has " << e.local_size() << '+'
                << e.ghost_local_size() << ' ' << kname(k)
                << "s, the decomposition " << l.local_size(r) << '+'
                << l.ghost_local_size(r) << '\n';
      }
    }
  bool const ok = hits_ == 0;
  finish();
  return ok;
}

void Checker::check_ghost_sets() {
  /* "What a rank imports" in doc/partitioning.md: every real zone sharing a
     face (point depth: a point) with a local zone, none without ghosts; with
     each, its sides on the faces and its corners at the points this rank
     holds.  A boundary zone is on the rank of the real zone behind its one
     face, and is never a ghost. */
  start("ghosts are the ones the ghost depth defines");
  Mesh const &m = *serial_;
  int const nz = m.zones.size(), ns = m.sides.size(), nc = m.corners.size();
  auto const s2z = host_index_map(*m.ds, "m:s>z");
  auto const s2f = host_index_map(*m.ds, "m:s>f");
  auto const c2z = host_index_map(*m.ds, "m:c>z");
  auto const c2p = host_index_map(*m.ds, "m:c>p");
  auto at = [](std::span<int const> const v, int const i) {
    return v[static_cast<std::size_t>(i)];
  };
  auto rank_of = [&](int const z) {
    return in(z, nz) && m.zones.mask[static_cast<std::size_t>(z)] >= 1
        ? d_->z2r[static_cast<std::size_t>(z)]
        : -1;
  };
  auto side_kept = [&](int const s) {
    return m.sides.mask[static_cast<std::size_t>(s)] != 0;
  };
  auto corner_kept = [&](int const c) {
    return m.corners.mask[static_cast<std::size_t>(c)] != 0;
  };

  //! (rank, serial index), sorted: the ghosts each rank should have
  using Pairs = std::vector<std::pair<int, int>>;
  Pairs zones, sides, corners;
  //! Every real zone of `zs` is a ghost of every other rank in `zs`
  auto across = [&](std::span<int const> const zs) {
    for (int const a : zs)
      for (int const b : zs)
        if (rank_of(a) != rank_of(b))
          zones.emplace_back(rank_of(a), b);
  };
  auto real_zone_of = [&](std::span<int const> const e2z, auto const &kept) {
    return [&, kept, e2z](
               int const e) { return kept(e) && rank_of(at(e2z, e)) >= 0; };
  };
  auto zone_of = [&](std::span<int const> const e2z) {
    return [e2z, &at](int const e) { return at(e2z, e); };
  };
  switch (d_->opt.ghosts) {
  case Ghost_Depth::NONE:
    break;
  case Ghost_Depth::FACE_ADJACENT: {
    CSR const on_face = build_csr(d_->faces.nglobal(), ns, zone_of(s2f),
        real_zone_of(s2z, side_kept), zone_of(s2z));
    for (int f = 0; f < on_face.nrows(); ++f)
      across(on_face[f]);
    break;
  }
  case Ghost_Depth::POINT_ADJACENT: {
    CSR const at_point = build_csr(d_->points.nglobal(), nc, zone_of(c2p),
        real_zone_of(c2z, corner_kept), zone_of(c2z));
    for (int p = 0; p < at_point.nrows(); ++p)
      across(at_point[p]);
    break;
  }
  }
  auto sort_unique = [](Pairs &v) {
    std::ranges::sort(v);
    v.erase(std::unique(v.begin(), v.end()), v.end());
  };
  sort_unique(zones);

  CSR const zone_sides = build_csr(nz, ns, zone_of(s2z), side_kept);
  CSR const zone_corners = build_csr(nz, nc, zone_of(c2z), corner_kept);
  for (auto const &[r, z] : zones) {
    for (int const s : zone_sides[z])
      if (d_->faces.local_index(r, at(s2f, s)) >= 0)
        sides.emplace_back(r, s);
    for (int const c : zone_corners[z])
      if (d_->points.local_index(r, at(c2p, c)) >= 0)
        corners.emplace_back(r, c);
  }
  sort_unique(sides);
  sort_unique(corners);

  /* Walk each rank's ghosts in the layout, ascending, against the rule's. */
  for (auto const &[k, want] : {std::pair{ZONE, &zones},
           std::pair{SIDE, &sides}, std::pair{CORNER, &corners}}) {
    Entity_Layout const &l = *d_->layouts()[static_cast<std::size_t>(k)];
    auto w = want->begin();
    for (int r = 0; r < n_ && !enough(); ++r) {
      std::span<int const> const have{
          l.ggid.data() + l.gstart[static_cast<std::size_t>(r)],
          static_cast<std::size_t>(l.ghost_local_size(r))};
      auto h = have.begin();
      while ((h != have.end() || (w != want->end() && w->first == r)) &&
          !enough()) {
        bool const more = w != want->end() && w->first == r;
        if (h != have.end() && (!more || *h < w->second)) {
          bad() << "rank " << r << " has ghost " << kname(k) << " (serial "
                << *h << "), which the ghost depth does not give it\n";
          ++h;
        } else if (h == have.end() || w->second < *h) {
          bad() << "rank " << r << " lacks ghost " << kname(k) << " (serial "
                << w->second << "), which the ghost depth gives it\n";
          ++w;
        } else {
          ++h;
          ++w;
        }
      }
      while (w != want->end() && w->first == r)
        ++w;
    }
  }
  finish();
}

void Checker::check_maps() {
  start("stored maps are the serial mesh's, renumbered");
  auto const layouts = d_->layouts();
  bool const ghosts = d_->opt.ghosts != Ghost_Depth::NONE;
  auto const s2f = host_index_map(*serial_->ds, "m:s>f");
  std::vector<char> named(static_cast<std::size_t>(d_->faces.nglobal()), 0);
  for (int s = 0; s < serial_->sides.size(); ++s)
    if (serial_->sides.mask[static_cast<std::size_t>(s)] != 0 &&
        in(s2f[static_cast<std::size_t>(s)], d_->faces.nglobal()))
      named[static_cast<std::size_t>(s2f[static_cast<std::size_t>(s)])] = 1;

  for (Map_Rule const &m : MAPS) {
    if (m.kind == IOTA && serial_->iotas.size() == 0)
      continue;
    Entity_Layout const &from = *layouts[static_cast<std::size_t>(m.kind)];
    Entity_Layout const &to = *layouts[static_cast<std::size_t>(m.target)];
    auto const whole = host_index_map(*serial_->ds, m.name);
    for (int r = 0; r < n_ && !enough(); ++r) {
      auto const part =
          host_index_map(*ranks_[static_cast<std::size_t>(r)]->ds, m.name);
      for (int l = 0; l < from.size(r) && !enough(); ++l) {
        int const g = from.global_index(r, l);
        int const sg = whole[static_cast<std::size_t>(g)];
        bool const target = in(sg, to.nglobal());
        int want = target ? to.local_index(r, sg) : -1;
        if (want < 0) {
          /* A serial entry with no target is carried as extract writes it. */
          bool allowed = !target && m.absent != Absent::FAILS;
          if (target)
            switch (m.absent) {
            case Absent::FAILS:
              break;
            case Absent::NO_ZONE:
              allowed = !ghosts || !named[static_cast<std::size_t>(g)];
              break;
            case Absent::ITSELF:
              allowed = !ghosts;
              break;
            case Absent::NO_PARTNER:
              allowed = l >= from.local_size(r) &&
                  d_->faces.local_index(r, s2f[static_cast<std::size_t>(sg)]) <
                      0;
              break;
            }
          if (!allowed) {
            where(bad(), r, m.kind, l)
                << " (serial " << g << ") has " << m.name << ' ' << sg
                << " in the serial mesh, which is not on this rank\n";
            continue;
          }
          want = m.absent == Absent::ITSELF ? l : -1;
        }
        int const have = part[static_cast<std::size_t>(l)];
        if (have != want)
          where(bad(), r, m.kind, l)
              << " (serial " << g << ") has " << m.name << ' ' << have
              << ", where serial " << sg << " gives " << want << '\n';
      }
    }
  }
  finish();
}

void Checker::check_ghost_records() {
  start("ghost records name the serial entity's rank, index and mask");
  for (int r = 0; r < n_ && !enough(); ++r)
    for (int k = 0; k < NKINDS && !enough(); ++k) {
      Entity const &e = entity(*ranks_[static_cast<std::size_t>(r)], k);
      Entity const &se = entity(*serial_, k);
      Entity_Layout const &l = *d_->layouts()[static_cast<std::size_t>(k)];
      std::size_t const nrec = e.cpy_idx.size();
      for (std::size_t i = 0; i < nrec && !enough(); ++i) {
        int const gl = e.cpy_idx[i];
        if (gl < e.local_size() || gl >= e.size())
          continue; // not a ghost's record; check_ghosts counts them
        int const g = l.global_index(r, gl);
        int const pe = l.owner[static_cast<std::size_t>(g)];
        int const si = pe >= 0 ? l.local_index(pe, g) : -1;
        int const mask = se.mask[static_cast<std::size_t>(g)];
        if (e.src_pe[i] != pe || e.src_idx[i] != si || e.ghost_mask[i] != mask)
          where(bad(), r, k, gl)
              << " (serial " << g << ") has source " << e.src_pe[i] << ':'
              << e.src_idx[i] << " and ghost_mask " << e.ghost_mask[i]
              << ", where the decomposition gives " << pe << ':' << si
              << " and the serial mesh " << mask << '\n';
      }
    }
  finish();
}

void Checker::check_pairing_by_index() {
  start("paired copies and sources are the same serial entity");
  auto const layouts = d_->layouts();
  for_each_pair([&](int const r, int const k, int const pe, std::size_t const j,
                    int const li, int const lo) {
    Entity_Layout const &l = *layouts[static_cast<std::size_t>(k)];
    int const a = l.global_index(r, li), b = l.global_index(pe, lo);
    if (a != b)
      where(bad(), r, k, li)
          << " (serial " << a << ") is element " << j
          << " of its copy list for rank " << pe << ", which offers "
          << kname(k) << ' ' << lo << " (serial " << b << ")\n";
  });
  finish();
}

Check_Result Checker::run_against_decomposition() {
  if (!lengths_ok() || !ranks_line_up() || !sizes_match())
    return res_;
  check_ghost_sets();
  check_maps();
  check_ghost_records();
  check_pairing_by_index();
  finish();
  return res_;
}

Check_Result Checker::run() {
  if (!lengths_ok() || !ranks_line_up())
    return res_;

  id_.reserve(ranks_.size());
  for (Mesh const *const m : ranks_)
    id_.emplace_back(*m);

  if (opt_.neighbors)
    check_neighbors();
  if (opt_.pairing)
    check_pairing();
  if (opt_.ghosts)
    check_ghosts();
  if (opt_.reassembly && serial_ != nullptr)
    check_reassembly();
  finish();
  return res_;
}

} // namespace

Check_Result check_partitions(std::span<Mesh const *const> const ranks,
    std::ostream &os, Check_Options const &opts) {
  return Checker{nullptr, ranks, os, opts}.run();
}

Check_Result check_partitions(Mesh const &serial,
    std::span<Mesh const *const> const ranks, std::ostream &os,
    Check_Options const &opts) {
  return Checker{&serial, ranks, os, opts}.run();
}

Check_Result check_decomposition(Mesh const &serial, Decomposition const &d,
    std::span<Mesh const *const> const ranks, std::ostream &os,
    Check_Options const &opts) {
  return Checker{&serial, ranks, os, opts, &d}.run_against_decomposition();
}

} // namespace Part
} // namespace Ume
