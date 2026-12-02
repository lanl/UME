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
  \file Ume/Partition_Reorder.hh

  Which rank each part is given, once the parts are decided: a permutation
  `part -> rank` that puts heavy neighbours close together on the machine.

  Renaming the parts leaves the zones, the duplicated points and the total
  traffic unchanged, but not the comm matrix: `Owner_Rule::LOWEST_RANK` picks
  the SOURCE of a shared entity by rank number, so renaming moves it.  Hence
  `place_ranks` rebuilds and re-measures rather than trusting the prediction.

  A `Machine` is a deliberately coarse tree of equal-sized groups over
  consecutively numbered ranks; what it captures is on-node against off-node
  traffic.
*/

#ifndef UME_PARTITION_REORDER_HH
#define UME_PARTITION_REORDER_HH 1

#include "Ume/Decompose.hh"
#include "Ume/Partition.hh"
#include "Ume/Partition_Metrics.hh"
#include <cstdint>
#include <span>
#include <string_view>
#include <vector>

namespace Ume {
namespace Part {

//! A machine as a tree of equal-sized groups over consecutive rank numbers
struct Machine {
  /*! Group sizes from the leaves up: `{ranks per node, nodes per switch}`.
      An empty list is a flat machine, on which every pair of ranks is equally
      far apart -- so every order costs the same and there is nothing to
      choose. */
  std::vector<int> levels;
  //! How many ranks the machine has room for; at least the part count
  int nranks{1};

  /*! Hops between two ranks: 0 when they share a leaf group, 1 when they
      share the group above it, and so on up to `depth()` for two ranks with
      nothing in common.  Symmetric, and 0 on the diagonal. */
  int distance(int a, int b) const;

  //! The most any pair of ranks can be apart
  int depth() const { return static_cast<int>(levels.size()); }
};

//! Read a machine from an `x`-separated list of group sizes, leaves first
/*! `"4"` is four ranks per node, `"4x2"` four per node and two nodes per
    switch.  A trailing level covering everything is implied, so a spec need
    not multiply out to `nranks` and `"64"` on a 16-rank job is one node.
    Throws `std::invalid_argument` on an empty spec, a malformed one, or a
    group size below 1. */
Machine parse_machine(std::string_view spec, int nranks);

//! What one exchange sweep costs on `mach`, in element-hops
/*! \f$\sum_{a \neq b} \mathrm{sent}(a,b) \cdot d(\mathrm{order}[a],
    \mathrm{order}[b])\f$.  `order` maps part to rank and must hold
    `m.nparts` distinct ranks in `[0, mach.nranks)`. */
std::int64_t hop_cost(
    Metrics const &m, Machine const &mach, std::span<int const> order);

//! Choose a rank order, and measure what it really achieved
/*! The order `reorder_ranks` chooses is applied, the decomposition rebuilt
    and measured, and the identity kept unless the rebuilt cost is lower.
    `before` and `after` are both measured, and `after <= before`.

    `z2r` must be a map `build_decomposition` accepts. */
struct Rank_Order {
  //! Part -> rank, and the identity when nothing was gained
  std::vector<int> order;
  //! Element-hops per exchange sweep, as measured before and after
  std::int64_t before{0}, after{0};
};
Rank_Order place_ranks(SOA_Idx::Mesh const &src, Zone_Map const &z2r,
    int nparts, Decompose_Options const &dopt, Machine const &mach);

//! Choose which rank each part should be given
/*! Greedy placement -- heaviest part first, then whichever unplaced part is
    most strongly tied to what is already down, into the free rank that costs
    least -- followed by pairwise swaps until no swap improves.  The identity
    order is refined the same way, and the cheaper of the two is returned,
    ties going to the refined identity.  A flat machine, or fewer than two
    parts, returns the identity untouched.  Each swap sweep costs
    \f$O(\mathrm{nparts}^3)\f$.

    This is a quadratic assignment problem, so nothing here is optimal; what
    is promised is only `hop_cost(result) <= hop_cost(identity)`. */
std::vector<int> reorder_ranks(Metrics const &m, Machine const &mach);

//! Rename the parts of `z2r` through `order`, leaving the -1 entries alone
/*! Throws `std::invalid_argument` if `z2r` names a part `order` has no entry
    for. */
void apply_rank_order(std::span<int const> order, Zone_Map &z2r);

} // namespace Part
} // namespace Ume

#endif
