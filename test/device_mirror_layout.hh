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
  \file device_mirror_layout.hh

  What test_device_mirror_layout.cc and device_mirror_layout_other.cc share.
  The two are compiled with opposite NDEBUG settings, so this holds data and
  constants only: an inline function here would be defined two ways in one
  program.
*/

#ifndef UME_TEST_DEVICE_MIRROR_LAYOUT_HH
#define UME_TEST_DEVICE_MIRROR_LAYOUT_HH

#include "Ume/device_mirror.hh"
#include <cstddef>
#include <vector>

namespace device_mirror_layout_test {

//! What one translation unit sees of DeviceMirror<int> and of Probe
struct Layout {
  bool ndebug;
  std::size_t mirror_size;
  std::size_t mirror_align;
  std::size_t probe_size;
};

namespace {

//! A class whose members depend on NDEBUG, so its size differs between units
struct Probe {
  int i;
#ifndef NDEBUG
  std::vector<int> v;
#endif
};

//! The Layout as the including translation unit sees it
constexpr Layout this_unit{
#ifdef NDEBUG
    true,
#else
    false,
#endif
    sizeof(Ume::DeviceMirror<int>), alignof(Ume::DeviceMirror<int>),
    sizeof(Probe)};

} // namespace

//! this_unit as device_mirror_layout_other.cc sees it
Layout other_unit_layout();

} // namespace device_mirror_layout_test

#endif
