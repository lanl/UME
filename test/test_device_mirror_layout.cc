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
  \file test_device_mirror_layout.cc

  Ume::DeviceMirror is in an installed header and Entity holds four of them,
  so a consumer compiled with the other NDEBUG setting than the library must
  see the same layout. device_mirror_layout_other.cc is such a consumer.
*/

#include "device_mirror_layout.hh"
#include <catch2/catch_test_macros.hpp>

TEST_CASE(
    "a DeviceMirror has one layout whatever NDEBUG is", "[DeviceMirror]") {
  auto const other = device_mirror_layout_test::other_unit_layout();
  auto const &here = device_mirror_layout_test::this_unit;
  /* The other unit does have the other setting, and it changes the size of
     a class whose members depend on it. */
  REQUIRE(other.ndebug != here.ndebug);
  REQUIRE(other.probe_size != here.probe_size);

  REQUIRE(other.mirror_size == here.mirror_size);
  REQUIRE(other.mirror_align == here.mirror_align);
}
