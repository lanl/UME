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
\file Ume/device_mirror.hh
*/

#ifndef UME_DEVICE_MIRROR_HH
#define UME_DEVICE_MIRROR_HH

#include "Ume/mem_exec_spaces.hh"
#include <Kokkos_Core.hpp>
#include <cassert>
#include <vector>

namespace Ume {

//! A read-only device copy of a host std::vector, uploaded only when stale
/*! For host data that kernels read but never write, and that changes rarely
    if at all once it is set up: the entity masks. The vector stays the only
    real copy; this keeps a snapshot of it in DevExecMemSpace, uploaded on the
    first view() and again only after invalidate(), or when the vector's
    length no longer matches the snapshot's.

    A std::vector cannot report a write through operator[], so code that
    writes the vector in place after a kernel may have read this copy has to
    call invalidate(), or view() goes on returning the old contents. In builds
    without NDEBUG, view() keeps a host shadow of what it uploaded and asserts
    that the vector still matches it, so a write that skipped invalidate()
    stops a Debug run rather than going stale.

    Each upload goes into a fresh allocation rather than over the previous
    one, so a view handed out earlier keeps the contents it was handed with.
    Kokkos must be initialized when view() first uploads, and the mirror
    destroyed before Kokkos is finalized. */
template <typename T> class DeviceMirror {
public:
  using view_type = Kokkos::View<T const *, DevExecMemSpace>;

  //! The device copy of `host`, uploading it first if it is stale
  view_type view(std::vector<T> const &host) const {
    if (!current_ || device_.extent(0) != host.size()) {
      Kokkos::View<T *, DevExecMemSpace> fresh(
          Kokkos::view_alloc(Kokkos::WithoutInitializing, "Ume::DeviceMirror"),
          host.size());
      Kokkos::deep_copy(fresh,
          Kokkos::View<T const *, HostSpace, Kokkos::MemoryUnmanaged>(
              host.data(), host.size()));
      device_ = fresh;
      current_ = true;
#ifdef NDEBUG
      has_shadow_ = false;
#else
      shadow_ = host;
      has_shadow_ = true;
#endif
    }
    assert(snapshot_matches(host) &&
        "a vector with a DeviceMirror was written in place without "
        "invalidate(), so its device copy is stale");
    return device_;
  }

  //! Mark the device copy stale, so that the next view() uploads again
  void invalidate() { current_ = false; }

#ifndef NDEBUG
  //! Whether `host` still holds what view() last uploaded, or true if that
  //! upload took no shadow (debug builds)
  bool snapshot_matches(std::vector<T> const &host) const {
    return !has_shadow_ || host == shadow_;
  }
#endif

private:
  mutable view_type device_;
  mutable bool current_ = false;
  /* Present whatever NDEBUG is: this header is installed, and a consumer may
     be compiled with the other setting than the library, so the layout must
     not depend on it. An upload compiled with NDEBUG takes no shadow and
     clears has_shadow_, and a view() compiled without it then skips the
     comparison. */
  mutable bool has_shadow_ = false;
  mutable std::vector<T> shadow_;
};

} // namespace Ume

#endif
