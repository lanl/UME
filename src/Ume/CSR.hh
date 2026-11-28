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
  \file Ume/CSR.hh

  A compressed-sparse-row table of ints, and the counting sort that builds one.

  Grouping "every item with key k" -- the sides on a face, the ranks holding a
  point, the zones adjacent to a zone -- is the same three passes wherever it
  is done: count the items per key, prefix-sum the counts into row starts, and
  place each item at its row's cursor.  The one property every user relies on
  is written down here once: the placing pass walks the items in index order,
  so the values of a row are in ascending item order.  Hand it items that are
  sorted by (key, value) and each row comes out ascending in value, which is
  what the local index order of a decomposition rests on.
*/

#ifndef UME_CSR_HH
#define UME_CSR_HH 1

#include <cstddef>
#include <functional>
#include <span>
#include <vector>

namespace Ume {

//! Row `r` is `value[start[r] .. start[r+1])`
struct CSR {
  std::vector<int> start, value;

  int nrows() const { return static_cast<int>(start.size()) - 1; }
  std::span<int const> operator[](int const r) const {
    auto const b = static_cast<std::size_t>(start[static_cast<std::size_t>(r)]);
    auto const e =
        static_cast<std::size_t>(start[static_cast<std::size_t>(r) + 1]);
    return std::span<int const>{value.data() + b, e - b};
  }
};

//! The `keep` that keeps everything
struct Keep_All {
  constexpr bool operator()(int) const { return true; }
};

//! Group items `[0, n_items)` into `n_rows` rows by counting sort
/*! Item `i` goes in row `key_of(i)` if `keep(i)` says so, and what is stored
    there is `value_of(i)` -- the item's own index unless told otherwise.  An
    item whose key is outside `[0, n_rows)` is left out as if `keep` had
    rejected it; a caller that wants to hear about one checks in `key_of`.
    Within a row the values are in ascending item order. */
template <class Key, class Keep = Keep_All, class Value = std::identity>
CSR build_csr(int const n_rows, int const n_items, Key const &key_of,
    Keep const &keep = {}, Value const &value_of = {}) {
  CSR csr;
  csr.start.assign(static_cast<std::size_t>(n_rows) + 1, 0);
  auto row_of = [&](int const i) {
    if (!keep(i))
      return -1;
    int const k = key_of(i);
    return (k >= 0 && k < n_rows) ? k : -1;
  };

  for (int i = 0; i < n_items; ++i)
    if (int const k = row_of(i); k >= 0)
      csr.start[static_cast<std::size_t>(k) + 1] += 1;
  for (int k = 0; k < n_rows; ++k)
    csr.start[static_cast<std::size_t>(k) + 1] +=
        csr.start[static_cast<std::size_t>(k)];

  csr.value.resize(static_cast<std::size_t>(csr.start.back()));
  std::vector<int> fill(csr.start.begin(), csr.start.end() - 1);
  for (int i = 0; i < n_items; ++i)
    if (int const k = row_of(i); k >= 0)
      csr.value[static_cast<std::size_t>(fill[static_cast<std::size_t>(k)]++)] =
          value_of(i);
  return csr;
}

} // namespace Ume

#endif
