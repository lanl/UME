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
\file Ume/Comm_Neighbors.hh
*/

#ifndef UME_COMM_NEIGHBORS_HH
#define UME_COMM_NEIGHBORS_HH 1

#include "Ume/utils.hh"
#include <vector>

namespace Ume {

//! Namespace for routines dealing with communication between mesh partitions
namespace Comm {

//! Identify the remote PE and communicating elements in a one-way pattern
/*! For sends, \p elements is a list of entity (zones, points, etc) indices that
    we are gathering into the send buffer.  For receives, it is a scatter
    pattern from the buffer into the entity. */
struct Neighbor {
  int pe;
  std::vector<int> elements;
  constexpr bool operator==(Neighbor const &rhs) const {
    return (pe == rhs.pe && elements == rhs.elements);
  }
};

using Neighbors = std::vector<Neighbor>;

//! Whether no element appears twice in `neighs`, under one remote or two
/*! An Entity's myCpys has to pass: a copy has one source, and a scatter
    overwrites each copy from the one buffer entry that names it.  Its mySrcs
    need not, since a source can have a copy on several remotes. */
bool elements_unique(Neighbors const &neighs);

//! Whether no remote of `neighs` lists an element twice
/*! What Buffers::unpack_device() needs of its list.  An Entity's mySrcs need
    not pass: a remote can hold several copies of one source. */
bool elements_unique_per_remote(Neighbors const &neighs);

} // namespace Comm

//! Binary write specialization for Ume::Comm::Neighbors
template <>
void write_bin<Comm::Neighbors>(
    std::ostream &os, Ume::Comm::Neighbors const &nvec);

//! Binary read specialization for Ume::Comm::Neighbors
template <>
void read_bin<Comm::Neighbors>(std::istream &is, Ume::Comm::Neighbors &nvec);

} // namespace Ume

#endif
