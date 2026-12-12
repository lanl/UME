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
  \file Ume/face_area.cc
*/

#include "Ume/face_area.hh"
#include "Ume/atomic_add.hh"
#include "Ume/mem_exec_spaces.hh"

namespace Ume {

using Mesh = SOA_Idx::Mesh;
using DBLA_T = DS_Types::DBLA_T;

void calc_face_area(Mesh &mesh, DBLA_T &face_area) {
  /* The masks are host vectors with device copies that are uploaded once and
     kept until the masks change. */
  auto const side_type = mesh.sides.device_mask();
  auto const face_comm_type = mesh.faces.device_comm_type();
  /* m:s>f, m:s>s2 and side_surz are array fields, so the kernel reads their
     device sides directly, copied from the host side only when that was
     modified since. */
  auto const s_to_f_map = Ume::device_read(mesh.ds->caccess_inta("m:s>f"));
  auto const s_to_s2_map = Ume::device_read(mesh.ds->caccess_inta("m:s>s2"));
  auto const surz = Ume::device_read(mesh.ds->caccess_vec3a("side_surz"));

  int const sl = mesh.sides.local_size();

  /* The output is an array the caller sized, zeroed here on the device: every
     element is about to be rewritten, so nothing is copied over first. */
  auto const d_face_area = Ume::device_overwrite(face_area);
  Kokkos::deep_copy(d_face_area, 0.0);

  Kokkos::parallel_for(
      "face_area", Kokkos::RangePolicy<DevExecSpace>(0, sl),
      KOKKOS_LAMBDA(const int s) {
        /* A side and its partner s2 cover the same part of the face, so take
           the lower-numbered of a real pair, or the real one if s2 is not; a
           side that is its own partner is the only one.  The pair relation is
           static and symmetric, so the choice does not depend on which of the
           two another thread has reached. */
        int const s2 = s_to_s2_map(s);
        if (side_type(s) >= 1 && (s <= s2 || side_type(s2) < 1)) {
          int const f = s_to_f_map(s);
          if (face_comm_type(f) < 3) { // Internal or master face
            double const side_area = vectormag(surz(s)); // Flat area
            ume_atomic_add(&d_face_area(f), side_area);
          }
        }
      });

  /* On the device: the kernel left the device side newest. */
  mesh.faces.scatter(face_area);
}

} // namespace Ume
