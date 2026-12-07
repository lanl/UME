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
\file Ume/array_types.hh
*/

#ifndef UME_ARRAY_TYPES_HH
#define UME_ARRAY_TYPES_HH

#include "memory.hh"
#include "utils.hh"
#include <concepts>

/* Basic scratch array types -- memory managed by Kokkos */

template <typename T>
using SArrayRank1 = Kokkos::View<T *, DefaultMemSpace>;

template <typename T>
using SArrayRank2 =
    Kokkos::View<T **, MemLayout, DefaultMemSpace>;

template <typename T>
using SArrayRank3 =
    Kokkos::View<T ***, MemLayout, DefaultMemSpace>;

template <typename T>
using SArrayRank4 =
    Kokkos::View<T ****, MemLayout, DefaultMemSpace>;

/* Memory pool scratch array allocators. These optionally fall back to the basic
 * Kokkos view scratch array types.
 * NOTE: These allocate in device memory and will always initialize to zero
 * unless an initialization value is provided following the required dimensions.
 */

template <typename T, bool useMemPool = true,
          typename CopyOpt = MemOpts::CopyInit>
inline auto NewArrayRank1(const std::string &name, const int dim0,
                          const T init_value = static_cast<T>(0),
                          CopyOpt &&opt = MemOpts::CopyInit{}) {
  if constexpr (useMemPool)
    return GetMemPool().GetView<T>(
        init_value, dim0, std::forward<CopyOpt>(opt));
  else
    return SArrayRank1<T>(name, static_cast<size_t>(dim0));
};

template <typename T, bool useMemPool = true,
          typename CopyOpt = MemOpts::CopyInit>
inline auto NewArrayRank2(const std::string &name, const int dim0,
                          const int dim1,
                          const T init_value = static_cast<T>(0),
                          CopyOpt &&opt = MemOpts::CopyInit{}) {
  if constexpr (useMemPool)
    return GetMemPool().GetView<T>(
        init_value, dim0, dim1, std::forward<CopyOpt>(opt));
  else
    return SArrayRank2<T>(
        name, static_cast<size_t>(dim0), static_cast<size_t>(dim1));
};

template <typename T, bool useMemPool = true,
          typename CopyOpt = MemOpts::CopyInit>
inline auto NewArrayRank3(const std::string &name, const int dim0,
                          const int dim1, const int dim2,
                          const T init_value = static_cast<T>(0),
                          CopyOpt &&opt = MemOpts::CopyInit{}) {
  if constexpr (useMemPool)
    return GetMemPool().GetView<T>(
        init_value, dim0, dim1, dim2, std::forward<CopyOpt>(opt));
  else
    return SArrayRank3<T>(name, static_cast<size_t>(dim0),
        static_cast<size_t>(dim1), static_cast<size_t>(dim2));
};

template <typename T, bool useMemPool = true,
          typename CopyOpt = MemOpts::CopyInit>
inline auto NewArrayRank4(const std::string &name, const int dim0,
                          const int dim1, const int dim2, const int dim3,
                          const T init_value = static_cast<T>(0),
                          CopyOpt &&opt = MemOpts::CopyInit{}) {
  if constexpr (useMemPool)
    return GetMemPool().GetView<T>(
        init_value, dim0, dim1, dim2, dim3, std::forward<CopyOpt>(opt));
  else
    return SArrayRank4<T>(name, static_cast<size_t>(dim0),
        static_cast<size_t>(dim1), static_cast<size_t>(dim2),
        static_cast<size_t>(dim3));
};

/* Array typedefs for mempool return types */

template <typename T>
using ArrayRank1 = Kokkos::View<T *, DefaultMemSpace, MemUnmanaged>;

/* Managed Rank-1 array type for Datastore-resident fields.
 * NOTE: unlike ArrayRank1, this view *owns* its allocation. The Datastore
 * holds the only handle to a field, so the view itself has to keep the memory
 * alive; an unmanaged view would leave the Datastore holding a dangling
 * pointer as soon as whatever allocated the memory went away. In particular,
 * assigning a NewArrayRank1() result into an unmanaged view slices off the
 * LifetimeWrapper reference count and releases the pool block immediately.
 * Kokkos must be initialized before one of these is resized/allocated, and
 * they must all be destroyed before Kokkos is finalized.
 */
template <typename T> using MArrayRank1 = Kokkos::View<T *, DefaultMemSpace>;

template <typename T>
using ArrayRank2 = Kokkos::View<T **, MemLayout, DefaultMemSpace, MemUnmanaged>;

template <typename T>
using ArrayRank3 =
    Kokkos::View<T ***, MemLayout, DefaultMemSpace, MemUnmanaged>;

template <typename T>
using ArrayRank4 =
    Kokkos::View<T ****, MemLayout, DefaultMemSpace, MemUnmanaged>;

namespace Ume {

//! Matches any Rank-1 Kokkos view
/*! Used to constrain the array overloads below so that they are preferred over
    the generic scalar `write_bin`/`read_bin` templates in utils.hh, which would
    otherwise happily memcpy the view *handle* instead of its contents. */
template <typename V>
concept Rank1View = Kokkos::is_view_v<V> && (V::rank() == 1);

/* Intent-named access to a Datastore field.  Code that reads a field asks for
   it through host_read() or device_read() rather than mirroring it itself, so
   that how a field is kept on each side can change behind these without
   touching their callers.  Writes still go through host_field_of() and
   host_field_writeback() below. */

//! A read-only, host-accessible form of a field of any Datastore type
/*! The field itself for the std::vector-backed field types.  For a Rank-1 view,
    a const HostSpace view of its contents, which aliases the original only
    when the view already lives in HostSpace, as in a host-only build.  Kokkos
    aliases a mirror only when the memory spaces are the same, so a view in any
    other space -- CudaUVMSpace included, host-accessible as it is -- is copied
    into a new HostSpace allocation on every call.  Used by code that indexes a
    field element-wise on the host, including code generic over the field
    type, such as Comm::Buffers<T>::pack. */
template <typename F> decltype(auto) host_read(F const &field) {
  if constexpr (Rank1View<F>) {
    auto const h = Kokkos::create_mirror_view_and_copy(HostSpace{}, field);
    return typename std::remove_cvref_t<decltype(h)>::const_type(h);
  } else
    return (field);
}

//! A read-only form of a Rank-1 view field, for a device kernel to capture
/*! The field already lives in DefaultMemSpace, so this is a const view of the
    same allocation; nothing is copied. */
template <Rank1View V> auto device_read(V const &field) {
  return typename V::const_type(field);
}

//! A host-accessible form of a field of any Datastore type, for writing
/*! The field itself for the std::vector-backed field types, and a HostSpace
    mirror holding a copy of its contents for a Rank-1 view (an alias of it
    only in a host-only build; see host_read()).  A caller that writes through
    the result therefore has to copy it back; see host_field_writeback(). */
template <typename F> decltype(auto) host_field_of(F &field) {
  if constexpr (Rank1View<F>)
    return Kokkos::create_mirror_view_and_copy(HostSpace{}, field);
  else
    return (field);
}

//! Copy a host field returned by host_field_of() back into a view field
/*! A no-op for the std::vector types, which host_field_of() aliases, and
    where `host` aliases `field` (a host-only build) the deep_copy is itself a
    no-op. */
template <typename F, typename H>
void host_field_writeback(F &field, H const &host) {
  if constexpr (Rank1View<F>)
    Kokkos::deep_copy(field, host);
  else
    (void)host;
}

//! Resize a Rank-1 view, preserving the overlapping elements
/*! Equivalent to Kokkos::resize(), but avoids the loop-bound underflow that
    Kokkos::resize() hits when either the old or new extent is zero.
    Contents are preserved because callers such as Entity::resize() grow an
    already-populated map and then read back the original elements. */
template <Rank1View V> void array_resize(V &data, size_t const len) {
  if (data.extent(0) == len)
    return;
  if (len == 0 || data.extent(0) == 0) {
    /* Nothing to carry over in either direction, so skip the copy entirely. */
    Kokkos::realloc(data, len);
    return;
  }
  Kokkos::resize(data, len);
}

//! Binary write for a Rank-1 view
/*! The on-disk format is identical to the std::vector overload in utils.hh, so
    a field can be migrated between INTV and INTA without invalidating existing
    Ume binary files. */
template <Rank1View V> void write_bin(std::ostream &os, V const &data) {
  using T = typename V::non_const_value_type;
  auto const h = host_read(data);
  size_t const len = h.extent(0);
  write_bin(os, len);
  if (len > 0) {
    os.write(reinterpret_cast<char const *>(h.data()),
        static_cast<std::streamsize>(sizeof(T) * len));
  }
  os << '\n';
}

//! Binary read for a Rank-1 view
/*! NOTE: this resizes `data` to the stored length, so Kokkos must already be
    initialized when this is called. */
template <Rank1View V> void read_bin(std::istream &is, V &data) {
  using T = typename V::non_const_value_type;
  size_t len{0};
  read_bin(is, len);
  /* A stream that ends inside the length word leaves the bytes it got in
     `len`; a failed read is an empty one.  Without this, a corrupt or
     truncated input reaches the allocator as a garbage length -- a wrong tag
     in the mesh format asks for 512 TiB and aborts, rather than failing the
     stream the way the std::vector reader in utils.hh does. */
  if (!is)
    len = 0;
  /* realloc rather than array_resize: the contents are about to be
     overwritten, so there is nothing worth preserving. */
  Kokkos::realloc(data, len);
  if (len > 0) {
    /* Read into a host mirror, then push it back to the view's space. The
       mirror aliases `data` when that is already in HostSpace, in which case
       the deep_copy is a no-op. */
    auto h = Kokkos::create_mirror_view(HostSpace{}, data);
    is.read(reinterpret_cast<char *>(h.data()),
        static_cast<std::streamsize>(sizeof(T) * len));
    Kokkos::deep_copy(data, h);
  }
  Ume::skip_line(is);
}

//! Element-wise equality for two Rank-1 views
/*! NOTE: Kokkos::View::operator== compares *handles* (is this the same
    allocation?), not contents, so it cannot be used to compare two
    independently-read fields. */
template <Rank1View V, Rank1View W>
bool array_equal(V const &lhs, W const &rhs) {
  if (lhs.extent(0) != rhs.extent(0))
    return false;
  auto const hl = host_read(lhs);
  auto const hr = host_read(rhs);
  for (size_t i = 0; i < hl.extent(0); ++i) {
    if (!(hl(i) == hr(i)))
      return false;
  }
  return true;
}

} // namespace Ume

#endif
