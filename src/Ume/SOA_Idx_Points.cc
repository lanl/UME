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
  \file Ume/SOA_Idx_Points.cc
*/

#include "Ume/SOA_Idx_Mesh.hh"
#include "Ume/atomic_add.hh"
#include "Ume/mem_exec_spaces.hh"
#include "Ume/soa_idx_helpers.hh"
#include <iostream>

namespace Ume {
namespace SOA_Idx {

/* --------------------------------- Points ---------------------------------*/

Points::Points(Mesh *mesh) : Entity{mesh} {
  // point coordinates
  ds().insert("pcoord", std::make_unique<Ume::DS_Entry>(Types::VEC3V));
  ds().insert("point_norm", std::make_unique<VAR_point_norm>(*this));
  ds().insert("m:p>zs", std::make_unique<VAR_point_to_zones>(*this));
  ds().insert("m:p>rc", std::make_unique<VAR_point_to_real_corners>(*this));
}

void Points::write(std::ostream &os) const {
  write_bin(os, std::string("points"));
  Entity::write(os);
  write_bin(os, ds().caccess_vec3v("pcoord"));
}

void Points::read(std::istream &is) {
  if (!read_tag(is, "points"))
    return;
  Entity::read(is);
  read_bin(is, ds().access_vec3v("pcoord"));
}

bool Points::operator==(Points const &rhs) const {
  return (Entity::operator==(rhs) &&
      ds().caccess_vec3v("pcoord") == rhs.ds().caccess_vec3v("pcoord"));
}

void Points::resize(int const local, int const total, int const ghost) {
  Entity::resize(local, total, ghost);
  (ds().access_vec3v("pcoord")).resize(total);
}

bool Points::VAR_point_to_zones::init_() const {
  VAR_INIT_PREAMBLE("VAR_point_to_zones");
  int const pll = points().size();
  int const cll = corners().size();
  int const zll = zones().size();
  auto const c2z{Ume::host_read(caccess_inta("m:c>z"))};
  auto const c2p{Ume::host_read(caccess_inta("m:c>p"))};
  auto &p2zs = mydata_intrr();

  p2zs.init(pll);
  std::vector<std::vector<int>> accum(pll);
  for (int c = 0; c < cll; ++c) {
    int const z = c2z[c];
    int const p = c2p[c];
    if (p < pll && z < zll) // Some c2z values are bad at ghost corners
      accum.at(p).push_back(z);
  }
  for (int p = 0; p < pll; ++p) {
    std::sort(accum[p].begin(), accum[p].end());
    p2zs.assign(p, accum[p].begin(), accum[p].end());
  }

  VAR_INIT_EPILOGUE;
}

bool Points::VAR_point_norm::init_() const {
  VAR_INIT_PREAMBLE("VAR_point_norm");
  int const pll = points().size();
  int const pl = points().local_size();
  int const sl = sides().local_size();
  auto const &s2s2{caccess_intv("m:s>s2")};
  auto const &s2p1{caccess_intv("m:s>p1")};
  auto const &s2p2{caccess_intv("m:s>p2")};
  auto const &side_surz{caccess_vec3v("side_surz")};
  auto const &smask{sides().mask};
  auto const &pmask{points().mask};
  auto &point_norm = mydata_vec3a();

  /* realloc rather than array_resize: every element is about to be
     accumulated into from zero. */
  Ume::array_realloc(point_norm, pll);

  /* This kernel runs on the host, so accumulate into the host side, zeroed
     here: array_realloc() to the extent it already had zeroes only the
     device side.  The device side is brought up to date when a kernel next
     reads it. */
  auto const h_point_norm_k = Ume::host_overwrite(point_norm);
  Kokkos::deep_copy(h_point_norm_k, Vec3(0.0));
  Kokkos::View<const Vec3 *, HostSpace> h_side_surz(
      side_surz.data(), side_surz.size());
  Kokkos::View<const int *, HostSpace> h_s2p1(s2p1.data(), s2p1.size());
  Kokkos::View<const int *, HostSpace> h_s2p2(s2p2.data(), s2p2.size());
  Kokkos::View<const int *, HostSpace> h_s2s2(s2s2.data(), s2s2.size());
  Kokkos::View<const short *, HostSpace> h_smask(smask.data(), smask.size());
  Kokkos::View<const short *, HostSpace> h_pmask(pmask.data(), pmask.size());

  Kokkos::parallel_for("Var_point_norm", Kokkos::RangePolicy<HostExecSpace>(0, sl),
      [&](const int s) {
        if (h_smask(s) == -1) { // boundary side (outside of real mesh)
          int const s2 = h_s2s2(s); // the corresponding real side
          int const p1 = h_s2p1(s2);
          int const p2 = h_s2p2(s2);
          ume_atomic_add(&h_point_norm_k(p1), h_side_surz(s2));
          ume_atomic_add(&h_point_norm_k(p2), h_side_surz(s2));
        }
      });

  /* Since points are shared among adjacent parallel ranks, we need to do a
     parallel sum. */
  points().gathscat(Comm::Op::SUM, point_norm);

  /* Ask for the host side again rather than keep the view from before the
     exchange: the gathscat is what last wrote it. */
  auto const h_point_norm = Ume::host_write(point_norm);
  Kokkos::parallel_for("normalize_point_norm",
      Kokkos::RangePolicy<HostExecSpace>(0, pl), [&](const int p) {
        if (h_pmask(p) < 0) {
          normalize(h_point_norm(p));
        }
      });

  VAR_INIT_EPILOGUE;
}

bool Points::VAR_point_to_real_corners::init_() const {
  VAR_INIT_PREAMBLE("VAR_point_to_zones");
  int const pll = points().size();
  int const cl = corners().local_size();
  auto const c2p{Ume::host_read(caccess_inta("m:c>p"))};
  auto const &cmask{corners().mask};
  auto &p2rc = mydata_intrr();

  p2rc.init(pll);
  std::vector<std::vector<int>> accum(pll);
  for (int c = 0; c < cl; ++c) {
    if (cmask[c] < 1)
      continue; // only take non-ghost/non-boundary corners
    int const p = c2p[c];
    accum.at(p).push_back(c);
  }
  for (int p = 0; p < pll; ++p) {
    p2rc.assign(p, accum[p].begin(), accum[p].end());
  }
  VAR_INIT_EPILOGUE;
}

} // namespace SOA_Idx
} // namespace Ume
