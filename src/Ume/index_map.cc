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
\file Ume/index_map.cc
*/

#include "Ume/index_map.hh"
#include "Ume/array_types.hh"
#include <algorithm>
#include <format>
#include <stdexcept>

namespace Ume {

namespace {

using INTV_T = DS_Types::INTV_T;
using INTA_T = DS_Types::INTA_T;

[[noreturn]] void not_an_int_map(
    char const *const caller, char const *const name) {
  throw std::logic_error(std::format(
      "{}: the Datastore holds no int map named \"{}\"", caller, name));
}

} // namespace

std::span<int const> host_index_map(Datastore const &ds, char const *name) {
  if (ds.holds<INTV_T>(name))
    return ds.caccess_intv(name);
  if (ds.holds<INTA_T>(name)) {
    auto const h = host_read(ds.caccess_inta(name));
    return {h.data(), h.extent(0)};
  }
  not_an_int_map("host_index_map", name);
}

void assign_index_map(
    Datastore &ds, char const *name, std::span<int const> const values) {
  if (ds.holds<INTV_T>(name)) {
    ds.access_intv(name).assign(values.begin(), values.end());
    return;
  }
  if (ds.holds<INTA_T>(name)) {
    auto const h = array_realloc_host(ds.access_inta(name), values.size());
    std::ranges::copy(values, h.data());
    return;
  }
  not_an_int_map("assign_index_map", name);
}

} // namespace Ume
