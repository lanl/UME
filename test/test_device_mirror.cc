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
  \file test_device_mirror.cc

  Tests for Ume::DeviceMirror, the cached read-only device copy of a host
  std::vector. They live with the GPU tests because they require an
  initialized Kokkos, and they read the copy back in a device kernel so that
  under CUDA they check device memory rather than a host alias.
*/

#include "Ume/device_mirror.hh"
#include "Ume/mem_exec_spaces.hh"
#include <catch2/catch_test_macros.hpp>
#include <vector>

/* Outside an anonymous namespace: nvcc places limits on the functions an
   extended (device) lambda may be defined in. */
namespace device_mirror_test {

//! The sum of a device view's elements, computed by a device kernel
template <class View> long device_sum(View const &d) {
  long sum = 0;
  Kokkos::parallel_reduce(
      "device_sum", Kokkos::RangePolicy<DevExecSpace>(0, d.extent(0)),
      KOKKOS_LAMBDA(int const i, long &s) { s += d(i); }, sum);
  return sum;
}

} // namespace device_mirror_test

using device_mirror_test::device_sum;
using Ume::DeviceMirror;

TEST_CASE("a device mirror uploads on first use and then keeps its copy",
    "[DeviceMirror]") {
  std::vector<short> host{1, 2, 3};
  DeviceMirror<short> mirror;
  auto const first = mirror.view(host);
  REQUIRE(first.extent(0) == 3);
  REQUIRE(device_sum(first) == 6);
  /* No upload the second time: the same allocation comes back. */
  REQUIRE(mirror.view(host).data() == first.data());
}

TEST_CASE("invalidate makes the next view upload again, into a fresh "
          "allocation",
    "[DeviceMirror]") {
  std::vector<int> host{1, 2, 3};
  DeviceMirror<int> mirror;
  auto const before = mirror.view(host);

  host[0] = 10;
  mirror.invalidate();
  auto const after = mirror.view(host);
  REQUIRE(device_sum(after) == 15);
  /* The earlier view keeps what it was handed with. */
  REQUIRE(after.data() != before.data());
  REQUIRE(device_sum(before) == 6);
}

TEST_CASE(
    "a change of length uploads again without invalidate", "[DeviceMirror]") {
  std::vector<short> host{1, 2, 3};
  DeviceMirror<short> mirror;
  REQUIRE(device_sum(mirror.view(host)) == 6);
  host.push_back(4);
  REQUIRE(device_sum(mirror.view(host)) == 10);
  host.clear();
  REQUIRE(mirror.view(host).extent(0) == 0);
}

#ifndef NDEBUG
TEST_CASE("a debug build sees an in-place write that skipped invalidate",
    "[DeviceMirror]") {
  std::vector<short> host{1, 2, 3};
  DeviceMirror<short> mirror;
  (void)mirror.view(host);
  REQUIRE(mirror.snapshot_matches(host));
  /* view() would assert on this; the check it asserts is what is tested. */
  host[1] = 7;
  REQUIRE_FALSE(mirror.snapshot_matches(host));
  mirror.invalidate();
  REQUIRE(device_sum(mirror.view(host)) == 11);
  REQUIRE(mirror.snapshot_matches(host));
}
#endif
