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
\file Ume/Comm_Buffers.hh
*/

#ifndef UME_COMM_BUFFERS_HH
#define UME_COMM_BUFFERS_HH 1

#include "Ume/Comm_Neighbors.hh"
#include "Ume/DS_Types.hh"
#include "Ume/device_mirror.hh"
#include <algorithm>
#include <iterator>
#include <type_traits>

namespace Ume {

namespace Comm {

//! Operations performed during gather communications
enum class Op { OVERWRITE, MAX, MIN, SUM };

//! Write `val` into the buffer, returning the position after it
template <class DST, class OutputIt>
OutputIt pack(DST const &val, OutputIt d_first) {
  if constexpr (std::is_scalar_v<DST>) {
    *d_first++ = val;
    return d_first;
  } else {
    return std::copy(std::begin(val), std::end(val), d_first);
  }
}

template <class InputIt, class DST> InputIt unpack(InputIt first, DST &val) {
  if constexpr (std::is_scalar_v<DST>) {
    val = *first++;
  } else {
    for (auto &e : val) {
      e = *first++;
    }
  }
  return first;
}

//! A collection of communication buffers for an entity
/*! The idea is that we have one aggregated communication buffer array, rather
   than one per PE, so that we can fill the buffer on a GPU using a simple
   map. */
template <class T> class Buffers {
public:
  using base_type = typename DS_Type_Info<T>::base_type;

public:
  //! Initialize based on entity neighbors
  /*! This creates a single communication buffer and a buffer index to entity
      index map that spans all of the neighboring partitions.  The device-side
      pack and unpack need the map on the device: given `device_map`, they take
      it from there, uploading it only when it is marked stale or changes
      length, rather than every time.  An Entity keeps one for each of its
      neighbor lists.  `unique_per_remote` says that
      Comm::elements_unique_per_remote(neighs) holds; unpack() stays on the
      host where it does not. */
  explicit Buffers(Neighbors const &neighs,
      DeviceMirror<size_t> const *device_map = nullptr,
      bool unique_per_remote = true);
  Buffers() = delete;

  /* You can write your own buffer pack/unpack functions using these
     functions */
  //! Get the entire buffer array
  base_type *get_buf() { return buf.data(); }
  //! The total number of entities being sent/receieved from all remotes
  constexpr size_t num_entries() const { return b2e_m.size(); }
  //! The map from buffer index to entity index.
  size_t const *buf2ent() const { return b2e_m.data(); }

  //! Fill the buffer from an entity-wide field
  /*! On whichever side holds the field's newest contents: the device, for an
      array field whose device side was modified since its host side was
      current, so that the field stays on the device and only the buffer is
      copied to the host for the transport; the host otherwise -- every
      std::vector field, and every field where DefaultMemSpace is HostSpace. */
  void pack(T const &entity_field);
  //! Scatter from buffer to field, combining field elements with Op
  /*! You may be getting values for a single element from multiple remotes, so
      Op is used to combine those with the existing value.  On the same side as
      pack(), by the same rule, except on the host when a remote lists an
      element twice: unpack_device()'s kernels would race. */
  void unpack(T &entity_field, Op op);

  //! pack() on the host, whatever the field is
  void pack_host(T const &entity_field);
  //! unpack() on the host, whatever the field is
  void unpack_host(T &entity_field, Op op);
  //! pack() in a device kernel, for an array field
  void pack_device(T const &entity_field)
    requires Rank1DualView<T>;
  //! unpack() in device kernels, for an array field
  /*! One kernel per remote, in remote order.  No remote may list an element
      twice (Comm::elements_unique_per_remote()): then no two entries of one
      kernel write the same element, and an element that several remotes send
      combines their values in remote order, as unpack_host() does: the
      results are the same, bit for bit, with no atomics. */
  void unpack_device(T &entity_field, Op op)
    requires Rank1DualView<T>;

public:
  //! Information for one remote process
  struct Remote {
    int pe; //!< the addess of the remote process
    size_t buf_offset; //!< offset of this remote into the b2e_m array
    int buf_len; //!< the number of entities exchanged with this remote
  };

  //! The list of remotes
  std::vector<Remote> remotes;

  //! A map from buffer indices to entity indices
  /*! ei = b2e_m[bi] means that the data in buf[bi] corresponds to the data in
      entity[ei]. The buffer indices come from Remote::buf_offset and
      Remove::buf_len. */
  std::vector<size_t> b2e_m;

  //! The actual communication buffer, used for all Remotes.
  std::vector<base_type> buf;

private:
  //! The buffer index to entity index map, on the device
  DeviceMirror<size_t>::view_type device_b2e() const;

  DeviceMirror<size_t> const *device_map_;
  bool unique_per_remote_;
};

} // namespace Comm
} // namespace Ume

#endif
