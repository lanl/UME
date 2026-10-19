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
  \file test_mem_pool.cc

  Tests for MemoryPoolAllocation claim/release bookkeeping. These use a
  private pool rather than the process-wide one from Ume::initialize() so
  that they cannot disturb other tests.
*/

#include "Ume/mem_exec_spaces.hh"
#include "Ume/memory.hh"
#include <catch2/catch_test_macros.hpp>

namespace {

constexpr unsigned block_size = 128;

//! A pool backed by plain host malloc/free, independent of the global pool.
MemoryPoolAllocation<HostSpace> make_test_pool(size_t const num_bytes) {
  return MemoryPoolAllocation<HostSpace>(
      num_bytes, block_size, [](size_t const n) -> void * { return malloc(n); },
      [](void *p) -> void { free(p); });
}

} // namespace

/*! Release() has to find the claim matching the pointer and erase it. A
    release that silently fails to find its claim (returning 0) leaks the
    blocks, and Finalize() then trips its assert(claims_.empty()). */
TEST_CASE("pool release reclaims blocks", "[MemoryPool]") {
  auto pool = make_test_pool(64 * block_size);

  void *p = pool.Claim(block_size);
  REQUIRE(p != nullptr);
  REQUIRE(pool.Release(p) == block_size);

  // Having been released, the same block is handed out again
  void *q = pool.Claim(block_size);
  REQUIRE(q == p);
  REQUIRE(pool.Release(q) == block_size);
}

/*! Release() walks claims_ backwards. With a loop that increments instead of
    decrements, releasing anything other than the last claim runs off the end
    of the vector, so exercise every release order. */
TEST_CASE("pool release in any order", "[MemoryPool]") {
  auto pool = make_test_pool(64 * block_size);

  SECTION("release first claim first") {
    void *a = pool.Claim(block_size);
    void *b = pool.Claim(block_size);
    void *c = pool.Claim(block_size);
    REQUIRE(a != b);
    REQUIRE(b != c);
    REQUIRE(pool.Release(a) == block_size);
    REQUIRE(pool.Release(b) == block_size);
    REQUIRE(pool.Release(c) == block_size);
  }

  SECTION("release middle claim first") {
    void *a = pool.Claim(block_size);
    void *b = pool.Claim(block_size);
    void *c = pool.Claim(block_size);
    REQUIRE(pool.Release(b) == block_size);
    REQUIRE(pool.Release(a) == block_size);
    REQUIRE(pool.Release(c) == block_size);
  }

  SECTION("release last claim first") {
    void *a = pool.Claim(block_size);
    void *b = pool.Claim(block_size);
    REQUIRE(pool.Release(b) == block_size);
    REQUIRE(pool.Release(a) == block_size);
  }

  /* If any release above failed to erase its claim, this would assert. */
  pool.Finalize();
}

TEST_CASE("pool zero-size claim", "[MemoryPool]") {
  auto pool = make_test_pool(8 * block_size);
  REQUIRE(pool.Claim(0) == nullptr);
  REQUIRE(pool.Release(nullptr) == 0);
  pool.Finalize();
}

/*! A multi-block claim must report its full size back on release. */
TEST_CASE("pool multi-block claim", "[MemoryPool]") {
  auto pool = make_test_pool(64 * block_size);
  void *p = pool.Claim(block_size * 3 + 1); // rounds up to 4 blocks
  REQUIRE(p != nullptr);
  REQUIRE(pool.Release(p) == 4 * block_size);
  pool.Finalize();
}
