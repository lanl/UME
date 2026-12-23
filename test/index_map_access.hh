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
  \file test/index_map_access.hh

  Read and write a mesh index map by name, whatever its storage type.

  Some index maps are INTV_T (std::vector<int>), others INTA_T (a DualView),
  and access_intv() throws std::bad_variant_access on an INTA_T one. These
  forward to Ume::host_index_map and Ume::assign_index_map, which ask the
  Datastore which type it holds and use an INTA_T map's host side.
*/

#ifndef UME_TEST_INDEX_MAP_ACCESS_HH
#define UME_TEST_INDEX_MAP_ACCESS_HH 1

#include "Ume/Datastore.hh"
#include "Ume/index_map.hh"
#include <vector>

namespace Ume::Test {

//! Overwrite the index map `name` with `values`
inline void set_index_map(Ume::Datastore &ds, char const *const name,
    std::vector<int> const &values) {
  Ume::assign_index_map(ds, name, values);
}

//! Return the index map `name` as a host-side vector
inline std::vector<int> get_index_map(
    Ume::Datastore const &ds, char const *const name) {
  auto const host = Ume::host_index_map(ds, name);
  return std::vector<int>(host.begin(), host.end());
}

} // namespace Ume::Test

#endif
