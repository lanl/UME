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

  Most index maps are INTV_T (std::vector<int>), but the corner maps have been
  migrated to INTA_T (a DualView with a side in the default memory space) so
  that the gradient kernels can index them on the device.  Tests that walk the
  maps generically should go through these helpers rather than calling
  access_intv() directly, which throws std::bad_variant_access on a migrated
  map.

  The INTA_T paths go through the map's host side, so these are host-callable
  regardless of where the map lives.
*/

#ifndef UME_TEST_INDEX_MAP_ACCESS_HH
#define UME_TEST_INDEX_MAP_ACCESS_HH 1

#include "Ume/DS_Types.hh"
#include "Ume/Datastore.hh"
#include "Ume/array_types.hh"
#include "Ume/mem_exec_spaces.hh"
#include <Kokkos_Core.hpp>
#include <string_view>
#include <vector>

namespace Ume::Test {

//! Whether `name` is stored as INTA_T rather than INTV_T
/*! Keep this in step with the Types::INTA entries registered in the entity
    constructors (see SOA_Idx_Corners.cc). */
inline bool is_array_map(std::string_view const name) {
  return name == "m:c>z" || name == "m:c>p" || name == "m:s>f" ||
      name == "m:s>s2";
}

//! Overwrite the index map `name` with `values`
inline void set_index_map(Ume::Datastore &ds, char const *const name,
    std::vector<int> const &values) {
  if (!is_array_map(name)) {
    ds.access_intv(name) = values;
    return;
  }
  auto &map = ds.access_inta(name);
  Ume::array_realloc(map, values.size());
  if (values.empty())
    return;
  auto const host = Ume::host_overwrite(map);
  for (size_t i = 0; i < values.size(); ++i)
    host(i) = values[i];
}

//! Return the index map `name` as a host-side vector
inline std::vector<int> get_index_map(
    Ume::Datastore const &ds, char const *const name) {
  if (!is_array_map(name))
    return ds.caccess_intv(name);
  auto const host = Ume::host_read(ds.caccess_inta(name));
  return std::vector<int>(host.data(), host.data() + host.extent(0));
}

} // namespace Ume::Test

#endif
