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
  \file Ume/partition_check.hh

  Consistency checks that need more than one partition to see.

  `mesh_audit` sees one mesh, so it cannot check that the ranks agree with
  each other.  Four things are checked:

  - **The neighbor lists pair up.**  Every `myCpys` entry naming rank P has
    exactly one `mySrcs` counterpart on P naming this rank, of the same
    length, and the entities it names are COPY or GHOST here and SOURCE there.
  - **The pairing is positional.**  `myCpys[P].elements[j]` here and
    `mySrcs[R].elements[j]` there are the *same entity*.  `Comm::Buffers`
    packs and unpacks by position, so a disagreement on order is a silent
    permutation of the data on the wire.
  - **Ghost sources are real.**  A ghost's `{src_pe, src_idx}` names an entity
    in the real index range of that rank, which is that same entity.
  - **The ranks reassemble.**  Counting each entity once -- on its SOURCE rank
    for a shared entity, on its owner for a ghosted one -- reproduces the
    serial mesh exactly, with nothing lost and nothing counted twice.

  ### Identifying an entity across two meshes

  Nothing in the file format carries a global index, so "the same entity" has
  to be answered geometrically.  Every check here identifies an entity by the
  set of point coordinates it is built on, taken from the stored maps and
  `pcoord` alone:

  | kind | coordinates |
  |---|---|
  | point | its own |
  | edge, side | its two endpoints |
  | corner, iota | its point |
  | face | the endpoints of the real sides on it |
  | zone | the points of its corners |

  Those are bit-identical between ranks, because `extract` copies `pcoord`,
  so the comparisons are exact.  Derived geometry (`fcoord`, `zcoord`) is not
  used: on ghosts it needs a scatter that has not happened here.

  A ghost is compared by containment rather than equality.  A rank imports
  only the part of a ghost zone that touches points it already holds, so the
  ghost's point set is a subset of the source zone's -- a proper one whenever
  the zone straddles the cut.

  ### Checking against the decomposition

  Containment is weak where a ghost zone touches the rank at one point: every
  zone around that point contains the ghost's coordinates.  A map that is out
  of range leaves an entity without a signature, which passes, and a map the
  signature does not use is not compared at all.  `check_decomposition` is
  given the `Decomposition` as well as the serial mesh, so it knows each
  entity's serial index and compares indices: every stored map, every ghost's
  record and every position of every neighbor list, on every rank.
*/

#ifndef UME_PARTITION_CHECK_HH
#define UME_PARTITION_CHECK_HH 1

#include "Ume/Decompose.hh"
#include "Ume/SOA_Idx_Mesh.hh"
#include <iosfwd>
#include <span>

namespace Ume {
namespace Part {

//! Which groups of cross-rank checks `check_partitions` should run
struct Check_Options {
  //! `myCpys`/`mySrcs` pair up one-to-one, with matching lengths and comm types
  bool neighbors{true};
  /*! Paired positions name the same entity.  Requires `neighbors`, which
      establishes that there is a pairing to walk. */
  bool pairing{true};
  //! Every ghost's `{src_pe, src_idx}` names that same entity, real, elsewhere
  bool ghosts{true};
  //! The ranks put the serial mesh back together; ignored without one
  bool reassembly{true};
  //! Maximum number of offending entities reported per failing check
  int max_reports{5};
};

//! What `check_partitions` found
struct Check_Result {
  //! Number of checks run
  int checks{0};
  //! Number of checks that found at least one problem
  int failed_checks{0};
  //! Total number of offending entities across all checks
  int problems{0};

  constexpr bool ok() const { return failed_checks == 0; }
  explicit constexpr operator bool() const { return ok(); }
};

//! Check that `ranks` are consistent with each other, writing problems to `os`
/*! Every stored array of every mesh must have its length
    (`SOA_Idx::array_length_problems`), and `ranks` must be indexed by rank:
    `ranks[r]->mype == r`, and every mesh must agree that there are
    `ranks.size()` of them.  If not, that is reported and nothing else is run
    -- every other check indexes the arrays by entity, and `ranks` by a rank
    number read out of a mesh. */
Check_Result check_partitions(std::span<SOA_Idx::Mesh const *const> ranks,
    std::ostream &os, Check_Options const &opts = {});

//! The same, and additionally that `ranks` reassemble into `serial`
Check_Result check_partitions(SOA_Idx::Mesh const &serial,
    std::span<SOA_Idx::Mesh const *const> ranks, std::ostream &os,
    Check_Options const &opts = {});

//! Check that `ranks` are what `extract` makes of `serial` and `d`
/*! Every stored array of every mesh, `serial` included, must have its
    length, `ranks[r]` must be rank `r`'s mesh, and the entity counts of
    `serial` and of each rank those of `d`; if not, that is reported and
    nothing else is run.  Then, by serial index:

    - each rank's ghost zones, sides and corners are the ones its ghost depth
      defines ("What a rank imports" in doc/partitioning.md), derived from
      the serial mesh;
    - every stored map, of every entity, is the serial entry renumbered into
      the rank's local indices.  The target may be missing from the rank
      only where `extract`'s import rule leaves it out: then `m:f>z1/z2` is
      -1 and `m:s>s2` the side itself, both only under `Ghost_Depth::NONE`
      (or, for a face, one that no side names), and a ghost side's `m:s>s5`
      is -1 when its partner's face is not on the rank.  Anywhere else, and
      for every other map, a missing target is a problem;
    - every ghost's `src_pe`/`src_idx` names the rank that holds it and its
      index there, and its `ghost_mask` is the serial mask;
    - paired positions of `myCpys` and `mySrcs` are the same serial entity.

    Of `opts`, only `max_reports` is read. */
Check_Result check_decomposition(SOA_Idx::Mesh const &serial,
    Decomposition const &d, std::span<SOA_Idx::Mesh const *const> ranks,
    std::ostream &os, Check_Options const &opts = {});

} // namespace Part
} // namespace Ume

#endif
