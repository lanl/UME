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
\file Ume/index_map.hh
*/

#ifndef UME_INDEX_MAP_HH
#define UME_INDEX_MAP_HH

#include "Ume/Datastore.hh"
#include <span>

namespace Ume {

//! The int map `name`, on the host, whatever the Datastore stores it as
/*! The span is valid until the map is resized or reassigned. For an `INTA_T`
    it views the host side, synced by this call, so it is for host code that
    runs no device kernel on the map while it holds the span.
    Throws std::logic_error if `name` is not an int map. */
[[nodiscard]] std::span<int const> host_index_map(
    Datastore const &ds, char const *name);

//! Replace int map `name` with `values`, whatever the Datastore stores it as
/*! The map takes the length of `values`, which must not view the map itself.
    Throws std::logic_error if `name` is not an int map. */
void assign_index_map(
    Datastore &ds, char const *name, std::span<int const> values);

} // namespace Ume

#endif
