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
#include <Kokkos_DualView.hpp>
#include <concepts>
#include <type_traits>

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

/* Rank-1 array type for Datastore-resident fields: a Kokkos::DualView, which
 * keeps a device copy in DefaultMemSpace and a host copy, records which side
 * was modified last, and copies between them only when one is stale.
 * NOTE: unlike ArrayRank1, this *owns* its allocations. The Datastore holds
 * the only handle to a field, so the handle itself has to keep the memory
 * alive. Copies of a DualView share its views and its record of which side
 * is current, as copies of a View share its allocation.
 * Reach the contents only through host_read(), host_write(),
 * host_overwrite(), device_read(), device_write() and device_overwrite()
 * below, never through view_host()/view_device() directly: those helpers do
 * the syncing and the marking, and a write that is not marked leaves the other
 * side stale without any error. Size one only through array_realloc() and
 * array_resize().
 * Where DefaultMemSpace is HostSpace (a host-only build) both sides are the
 * same allocation and the bookkeeping is skipped; under CudaUVMSpace they are
 * also one allocation, but the bookkeeping runs. Only a discrete device space
 * such as CudaSpace has two copies, so only there does a missing mark show.
 * Kokkos must be initialized before one of these is resized/allocated, and
 * they must all be destroyed before Kokkos is finalized.
 */
template <typename T>
using DArrayRank1 = Kokkos::DualView<T *, DefaultMemSpace>;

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
template <typename V>
concept Rank1View = Kokkos::is_view_v<V> && (V::rank() == 1);

//! Matches the DualView a Rank-1 Datastore array field is stored as
/*! Used to constrain the array overloads below so that they are preferred over
    the generic scalar `write_bin`/`read_bin` templates in utils.hh, which would
    otherwise happily memcpy the DualView *handle* instead of its contents. */
template <typename F>
concept Rank1DualView = Kokkos::is_dual_view_v<F> && (F::t_dev::rank() == 1);

namespace detail {

//! Fence before the host touches a field's host side, if that is managed
/*! Under CudaUVMSpace a DualView's host side is managed memory, which on a GPU
    without concurrentManagedAccess (this WSL2 stack, Windows) the host must
    not touch while any kernel is running. A sync that copies fences, but one
    that finds the host side already current does nothing, so the host helpers
    fence here before handing out a view of managed memory. Where the host side
    is HostSpace -- a host-only build, or a discrete device space -- this is
    nothing. */
template <Rank1DualView F> void fence_if_host_side_is_managed() {
  if constexpr (!std::is_same_v<typename F::t_host::memory_space, HostSpace>)
    Kokkos::fence("Ume: host access to a field in managed memory");
}

} // namespace detail

/* Intent-named access to a Datastore field. Each returns a view of the side
   asked for, after syncing it from the other side if that one is newer, and
   the write forms mark the side modified, so that the other side is brought
   up to date only when it is next asked for. For the std::vector field types
   the host forms are the field itself, so code generic over the field type,
   such as Comm::Buffers<T>, works for both.

   - *_read:      sync, then a const view.
   - *_write:     sync, mark modified, then a view: for writing some elements
                  and keeping the rest.
   - *_overwrite: mark modified without syncing, then a view: for writing
                  every element, so that the other side is not copied over
                  only to be overwritten.

   Ask again each time: a view kept from an earlier call is not synced by a
   later write on the other side, and writing through a kept *_write view
   after the other side has been marked modified leaves one side stale.

   The read forms take the field by const reference. A copy of a DualView
   shares its record of which side is current, so syncing through a copy
   brings the original up to date: a sync changes where the contents are,
   not what they are. */

//! A read-only, host-accessible form of a field of any Datastore type
template <typename F> decltype(auto) host_read(F const &field) {
  if constexpr (Rank1DualView<F>) {
    F shared{field};
    shared.sync_host();
    detail::fence_if_host_side_is_managed<F>();
    /* t_host::const_type, not t_host_const: DualView's t_host_const is the
       host_mirror_type of a const view, and host_mirror_type drops the
       const, so it is writable despite its name. */
    return typename F::t_host::const_type(shared.view_host());
  } else
    return (field);
}

//! A host-accessible form of a field of any Datastore type, for writing
template <typename F> decltype(auto) host_write(F &field) {
  if constexpr (Rank1DualView<F>) {
    field.sync_host();
    field.modify_host();
    detail::fence_if_host_side_is_managed<F>();
    return typename F::t_host(field.view_host());
  } else
    return (field);
}

//! host_write() for a caller that is about to write every element
template <typename F> decltype(auto) host_overwrite(F &field) {
  if constexpr (Rank1DualView<F>) {
    field.clear_sync_state();
    field.modify_host();
    detail::fence_if_host_side_is_managed<F>();
    return typename F::t_host(field.view_host());
  } else
    return (field);
}

//! A read-only form of a field, for a device kernel to capture
/*! Capture the returned view, never the DualView itself. */
template <Rank1DualView F> auto device_read(F const &field) {
  F shared{field};
  shared.sync_device();
  return typename F::t_dev_const(shared.view_device());
}

//! A form of a field for a device kernel to write through
template <Rank1DualView F> auto device_write(F &field) {
  field.sync_device();
  field.modify_device();
  return typename F::t_dev(field.view_device());
}

//! device_write() for a kernel that is about to write every element
template <Rank1DualView F> auto device_overwrite(F &field) {
  field.clear_sync_state();
  field.modify_device();
  return typename F::t_dev(field.view_device());
}

//! The number of elements in a field of any Datastore vector or array type
template <typename F> std::size_t field_size(F const &field) {
  if constexpr (Rank1DualView<F>)
    return field.extent(0);
  else
    return field.size();
}

//! Reallocate a field to `len` zeroed elements, discarding its contents
/*! The zero is `T(0)`, filled on the device side, rather than Kokkos's own
    initialization: that value-initializes each element, and Vec3's default
    constructor leaves its components uninitialized, so a new allocation and,
    on a realloc to the same extent, the fill with `value_type{}` would both be
    garbage. Kokkos::realloc() to the same extent also marks both sides
    current, leaving the host side holding the old contents as though they
    were synced; marking the device side modified afterwards makes the next
    host access copy the zeros over. Callers that go on to fill every element
    on the host ask for host_overwrite() next, which drops that mark again. */
template <Rank1DualView F> void array_realloc(F &field, size_t const len) {
  using T = typename F::non_const_value_type;
  Kokkos::realloc(Kokkos::WithoutInitializing, field, len);
  Kokkos::deep_copy(field.view_device(), T(0));
  field.modify_device();
}

//! array_realloc() for a caller that is about to fill the field on the host
/*! Sizes the field to `len` and returns its host side zeroed, marked modified:
    the device side is not touched, and is brought up to date when a kernel
    next reads it. array_realloc() zeroes the device side, which a caller that
    accumulates on the host would only overwrite: a fill kernel for nothing,
    and under CudaUVMSpace a device write to managed memory that the host then
    has to fault back. */
template <Rank1DualView F> auto array_realloc_host(F &field, size_t const len) {
  using T = typename F::non_const_value_type;
  if (field.extent(0) != len)
    Kokkos::realloc(Kokkos::WithoutInitializing, field, len);
  auto const h = host_overwrite(field);
  Kokkos::deep_copy(h, T(0));
  return h;
}

//! Resize a field, preserving the overlapping elements
/*! Equivalent to Kokkos::resize(), but avoids the loop-bound underflow that
    Kokkos::resize() hits when either the old or new extent is zero.
    Contents are preserved because callers such as Entity::resize() grow an
    already-populated map and then read back the original elements. A DualView
    resizes the side modified last (the device side when both are current) and
    gives the other side fresh zeroed storage, marked stale. */
template <Rank1DualView F> void array_resize(F &field, size_t const len) {
  if (field.extent(0) == len)
    return;
  if (len == 0 || field.extent(0) == 0) {
    /* Nothing to carry over in either direction, so skip the copy entirely. */
    array_realloc(field, len);
    return;
  }
  Kokkos::resize(field, len);
}

//! Binary write for a Rank-1 array field
/*! The on-disk format is identical to the std::vector overload in utils.hh, so
    a field can be migrated between INTV and INTA without invalidating existing
    Ume binary files. */
template <Rank1DualView F> void write_bin(std::ostream &os, F const &data) {
  using T = typename F::non_const_value_type;
  auto const h = host_read(data);
  size_t const len = h.extent(0);
  write_bin(os, len);
  if (len > 0) {
    os.write(reinterpret_cast<char const *>(h.data()),
        static_cast<std::streamsize>(sizeof(T) * len));
  }
  os << '\n';
}

//! Binary read for a Rank-1 array field
/*! NOTE: this resizes `data` to the stored length, so Kokkos must already be
    initialized when this is called. */
template <Rank1DualView F> void read_bin(std::istream &is, F &data) {
  using T = typename F::non_const_value_type;
  size_t len{0};
  read_bin(is, len);
  /* A stream that ends inside the length word leaves the bytes it got in
     `len`; a failed read is an empty one.  Without this, a corrupt or
     truncated input reaches the allocator as a garbage length -- a wrong tag
     in the mesh format asks for 512 TiB and aborts, rather than failing the
     stream the way the std::vector reader in utils.hh does. */
  if (!is)
    len = 0;
  array_realloc(data, len);
  if (len > 0) {
    /* Read straight into the host side; the device side is brought up to
       date when a kernel next asks for it. */
    auto const h = host_overwrite(data);
    is.read(reinterpret_cast<char *>(h.data()),
        static_cast<std::streamsize>(sizeof(T) * len));
  }
  Ume::skip_line(is);
}

/* A plain Rank-1 view is not a Datastore field type any longer. These would
   otherwise fall through to the generic scalar templates in utils.hh and
   write or read the view *handle*. */
template <Rank1View V> void write_bin(std::ostream &os, V const &data) = delete;
template <Rank1View V> void read_bin(std::istream &is, V &data) = delete;

//! Element-wise equality for two Rank-1 array fields
/*! NOTE: Kokkos::View::operator== compares *handles* (is this the same
    allocation?), not contents, so it cannot be used to compare two
    independently-read fields. */
template <Rank1DualView F, Rank1DualView G>
bool array_equal(F const &lhs, G const &rhs) {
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
