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
  \file device_mirror_layout_other.cc

  A translation unit compiled with the opposite NDEBUG from the rest of its
  executable, as a consumer of the installed headers may be. The macro is
  flipped here, before any include, rather than by a compile option, whose
  effect would depend on where the build puts its own -DNDEBUG. Nothing here
  may instantiate a DeviceMirror member function.
*/

#ifdef NDEBUG
#undef NDEBUG
#else
#define NDEBUG
#endif

#include "device_mirror_layout.hh"

device_mirror_layout_test::Layout
device_mirror_layout_test::other_unit_layout() {
  return this_unit;
}
