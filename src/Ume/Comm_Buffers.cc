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
  \file Ume/Comm_Buffers.cc

  Implementation and explicit instantiation for Buffers<T>.
*/

#include "Ume/Comm_Buffers.hh"
#include "Ume/array_types.hh"
#include "Ume/mem_exec_spaces.hh"
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <type_traits>
#include <vector>

namespace Ume {
namespace Comm {

template <class T>
Buffers<T>::Buffers(
    Neighbors const &neighs, DeviceMirror<size_t> const *const device_map)
    : remotes{neighs.size()}, device_map_{device_map} {
  auto const entries_per_elem = DS_Type_Info<T>::elem_len;
  size_t count{0};
  for (size_t ni = 0; ni < neighs.size(); ++ni) {
    // Set the remote PE
    remotes[ni].pe = neighs[ni].pe;
    // Set the offset of this PE's data into the aggregated buffer
    remotes[ni].buf_offset = count * entries_per_elem;
    // Set the length of this PE's data in the aggregated buffer
    remotes[ni].buf_len =
        static_cast<int>(neighs[ni].elements.size() * entries_per_elem);
    // Add these elements to the bufIdx_to_EntIdx map
    b2e_m.insert(
        b2e_m.end(), neighs[ni].elements.begin(), neighs[ni].elements.end());
    // Advance the total count
    count += neighs[ni].elements.size();
  }
  // Resize the aggregated buffer
  buf.resize(count * entries_per_elem);
}

namespace detail {

//! Component `k` of a field element: the element itself for a scalar
template <class E>
KOKKOS_INLINE_FUNCTION auto &component(E &element, int const k) {
  if constexpr (std::is_scalar_v<std::remove_const_t<E>>) {
    (void)k;
    return element;
  } else {
    return element[k];
  }
}

//! The buffer-to-entity map, copied to the device
inline Kokkos::View<size_t const *, DevExecMemSpace> device_map(
    std::vector<size_t> const &b2e) {
  Kokkos::View<size_t *, DevExecMemSpace> map(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "Comm::Buffers::map"),
      b2e.size());
  Kokkos::deep_copy(map,
      Kokkos::View<size_t const *, HostSpace, Kokkos::MemoryUnmanaged>(
          b2e.data(), b2e.size()));
  return map;
}

/* The kernels are in free functions rather than in the members: nvcc places
   limits on the functions an extended (device) lambda may be defined in. */

//! A device buffer for `n` base values, scratch from the memory pool
template <class B> auto device_buffer(std::size_t const n) {
  return NewArrayRank1<B>("Comm::Buffers::buf", static_cast<int>(n), B(0),
      MemOpts::DoNotCopyInit{});
}

template <class F, class B>
void pack_device(F const &field,
    Kokkos::View<size_t const *, DevExecMemSpace> const &d_map,
    std::vector<B> &buf) {
  using E = typename F::non_const_value_type;
  constexpr int len = static_cast<int>(DS_Type_Info<F>::elem_len);
  auto const d_field = Ume::device_read(field);
  auto const d_buf = device_buffer<B>(buf.size());
  Kokkos::parallel_for(
      "Comm::Buffers::pack",
      Kokkos::RangePolicy<DevExecSpace>(
          0, static_cast<int64_t>(d_map.extent(0))),
      KOKKOS_LAMBDA(int64_t const i) {
        E const &element = d_field(d_map(i));
        for (int k = 0; k < len; ++k)
          d_buf(i * len + k) = component(element, k);
      });
  /* Blocking: the transport reads the host buffer next. */
  Kokkos::deep_copy(Kokkos::View<B *, HostSpace, Kokkos::MemoryUnmanaged>(
                        buf.data(), buf.size()),
      d_buf);
}

template <class F, class B, class R>
void unpack_device(F &field, std::vector<R> const &remotes,
    [[maybe_unused]] std::vector<size_t> const &b2e, // read by the Debug check
    Kokkos::View<size_t const *, DevExecMemSpace> const &d_map,
    std::vector<B> const &buf, Op const op) {
  using E = typename F::non_const_value_type;
  constexpr int len = static_cast<int>(DS_Type_Info<F>::elem_len);
#ifndef NDEBUG
  /* What makes one kernel per remote race-free. */
  for (R const &r : remotes) {
    auto const first =
        b2e.begin() + static_cast<std::ptrdiff_t>(r.buf_offset / len);
    std::vector<size_t> entities(first, first + r.buf_len / len);
    std::ranges::sort(entities);
    assert(std::ranges::adjacent_find(entities) == entities.end() &&
        "an entity listed twice for one remote");
  }
#endif
  /* Only the exchanged entries are written, so the rest have to be current
     on the device side too: device_write(), not device_overwrite(). */
  auto const d_field = Ume::device_write(field);
  auto const d_buf = device_buffer<B>(buf.size());
  Kokkos::deep_copy(d_buf,
      Kokkos::View<B const *, HostSpace, Kokkos::MemoryUnmanaged>(
          buf.data(), buf.size()));
  for (R const &r : remotes) {
    auto const first = static_cast<int64_t>(r.buf_offset / len);
    auto const last = first + static_cast<int64_t>(r.buf_len / len);
    Kokkos::parallel_for(
        "Comm::Buffers::unpack", Kokkos::RangePolicy<DevExecSpace>(first, last),
        KOKKOS_LAMBDA(int64_t const i) {
          E val;
          for (int k = 0; k < len; ++k)
            component(val, k) = d_buf(i * len + k);
          E &element = d_field(d_map(i));
          /* The host loop's std::max(element, val) and std::min(element,
             val), spelled out for the device. */
          switch (op) {
          case Op::MAX:
            if (element < val)
              element = val;
            break;
          case Op::MIN:
            if (val < element)
              element = val;
            break;
          case Op::OVERWRITE:
            element = val;
            break;
          case Op::SUM:
            element += val;
            break;
          }
        });
  }
}

} // namespace detail

template <class T> void Buffers<T>::pack(T const &field) {
  if constexpr (Rank1DualView<T>) {
    if (field.need_sync_host()) {
      pack_device(field);
      return;
    }
  }
  pack_host(field);
}

template <class T> void Buffers<T>::unpack(T &field, Op op) {
  if constexpr (Rank1DualView<T>) {
    if (field.need_sync_host()) {
      unpack_device(field, op);
      return;
    }
  }
  unpack_host(field, op);
}

template <class T>
DeviceMirror<size_t>::view_type Buffers<T>::device_b2e() const {
  return device_map_ != nullptr ? device_map_->view(b2e_m)
                                : detail::device_map(b2e_m);
}

template <class T>
void Buffers<T>::pack_device(T const &field)
  requires Rank1DualView<T>
{
  detail::pack_device(field, device_b2e(), buf);
}

template <class T>
void Buffers<T>::unpack_device(T &field, Op op)
  requires Rank1DualView<T>
{
  detail::unpack_device(field, remotes, b2e_m, device_b2e(), buf, op);
}

/* NOTE: the host forms index the field element-wise on the host, so they go
   through Ume::host_read() and Ume::host_write(). Those are the identity for
   the std::vector field types; for an array field (DBLA_T, VEC3A_T) they give
   its host side, synced from the device side first if that is newer, and
   host_write() marks the host side modified so that the device side is
   brought up to date when a kernel next reads it. */
template <class T> void Buffers<T>::pack_host(T const &field) {
  const size_t N = num_entries();
  base_type *buf = get_buf();
  size_t const *map = buf2ent();
  /* decltype(auto), not auto: for the std::vector field types host_read()
     returns a reference to the field itself, and `auto` would copy it. */
  decltype(auto) h_field = Ume::host_read(field);
  for (size_t i = 0; i < N; ++i) {
    buf = Comm::pack(h_field[map[i]], buf);
  }
}

template <class T> void Buffers<T>::unpack_host(T &field, Op op) {
  const size_t N = num_entries();
  base_type const *buf = get_buf();
  size_t const *map = buf2ent();
  /* Only the exchanged entries are written, so the rest have to be current
     on the host side too: host_write(), not host_overwrite(). */
  decltype(auto) h_field = Ume::host_write(field);

  switch (op) {
  case Op::MAX: {
    typename T::value_type val;
    for (size_t i = 0; i < N; ++i) {
      buf = Comm::unpack(buf, val);
      h_field[map[i]] = std::max(h_field[map[i]], val);
    }
  } break;
  case Op::MIN: {
    typename T::value_type val;
    for (size_t i = 0; i < N; ++i) {
      buf = Comm::unpack(buf, val);
      h_field[map[i]] = std::min(h_field[map[i]], val);
    }
  } break;
  case Op::OVERWRITE: {
    /* An entry listed twice would be overwritten by whichever comes last.
       Mesh::read refuses a mesh whose copies are listed twice, once, rather
       than every unpack checking its map. */
    for (size_t i = 0; i < N; ++i)
      buf = Comm::unpack(buf, h_field[map[i]]);
  } break;
  case Op::SUM: {
    typename T::value_type val;
    for (size_t i = 0; i < N; ++i) {
      buf = Comm::unpack(buf, val);
      h_field[map[i]] += val;
    }
  } break;
  }
}

template class Buffers<DS_Types::INTV_T>;
template class Buffers<DS_Types::DBLV_T>;
template class Buffers<DS_Types::DBLA_T>;
template class Buffers<DS_Types::VEC3A_T>;
template class Buffers<DS_Types::VEC3V_T>;

} // namespace Comm
} // namespace Ume
