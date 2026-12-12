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
  \file Ume/gradient.cc
*/

#include "Ume/gradient.hh"
#include "Ume/atomic_add.hh"
#include "Ume/mem_exec_spaces.hh"
#include <format>
#include <ostream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace Ume {

using DBLV_T = DS_Types::DBLV_T;
using DBLA_T = DS_Types::DBLA_T;
using VEC3V_T = DS_Types::VEC3V_T;
using VEC3A_T = DS_Types::VEC3A_T;
using VEC3_T = DS_Types::VEC3_T;

void gradzatz(Ume::SOA_Idx::Mesh &mesh, DBLA_T const &zone_field,
    VEC3A_T &zone_gradient, VEC3A_T &point_gradient) {
  /* NOTE: m:c>z, m:c>p, corner_vol, corner_csurf and point_norm are array
     fields, so the kernels below read their device sides directly; those are
     copied from the host side only when it was modified since. */
  auto const c_to_z_map = Ume::device_read(mesh.ds->caccess_inta("m:c>z"));
  auto const c_to_p_map = Ume::device_read(mesh.ds->caccess_inta("m:c>p"));
  int const num_local_corners = mesh.corners.local_size();
  auto const corner_type = mesh.corners.device_mask();
  auto const corner_volume =
      Ume::device_read(mesh.ds->caccess_dbla("corner_vol"));
  auto const csurf = Ume::device_read(mesh.ds->caccess_vec3a("corner_csurf"));
  auto const point_normal =
      Ume::device_read(mesh.ds->caccess_vec3a("point_norm"));
  auto const point_type = mesh.points.device_mask();

  int const pll = mesh.points.size();
  int const pl = mesh.points.local_size();
  int const cl = mesh.corners.local_size();

  /* The outputs are arrays, zeroed on the device: array_realloc() to the
     extent they already have keeps their allocations and fills the device
     side, so nothing is copied over only to be overwritten. */
  Ume::array_realloc(point_gradient, pll);
  Ume::array_realloc(zone_gradient, mesh.zones.size());

  /* Scratch, from the memory pool, zeroed: no cudaMalloc per call. The zone
     volume never leaves the device. The point volume is summed across
     ranks, so it has to be an array for the exchange: a DualView that adopts
     the pool block as its device side, with a host side for the exchange to
     fall back on (the same allocation where host and device share memory).
     Adopting marks both sides current, but only the device side was zeroed,
     so it is marked modified. The pool blocks live as long as these
     handles, which outlive every use of the views. */
  auto const zone_volume_block =
      NewArrayRank1<double>("zone_volume", mesh.zones.size());
  auto const point_volume_block = NewArrayRank1<double>("point_volume", pll);
  DBLA_T::t_dev const point_volume_device(point_volume_block);
  DBLA_T point_volume(point_volume_device,
      Kokkos::create_mirror_view(
          Kokkos::WithoutInitializing, point_volume_device));
  point_volume.modify_device();
  auto const d_zone_volume = zone_volume_block;

  auto d_point_gradient = Ume::device_write(point_gradient);
  auto const d_point_volume = Ume::device_write(point_volume);
  /* An array: its device side is copied from the host side only when that was
     modified since, so a field that does not change between calls is copied
     once. */
  auto const d_zone_field = Ume::device_read(zone_field);


  Kokkos::parallel_for(
      "gradzatz-1", Kokkos::RangePolicy<DevExecSpace>(0, cl),
      KOKKOS_LAMBDA(const int c) {
        if (corner_type(c) >= 1) {
          // Only operate on interior corners
          int const z = c_to_z_map(c);
          int const p = c_to_p_map(c);
          ume_atomic_add(&d_point_volume(p), corner_volume(c));
          ume_atomic_add(&d_point_gradient(p), csurf(c) * d_zone_field(z));
        }
      });

  /* gathscat works on the host side, so "gradzatz-1"'s accumulation has to
     come back from the device before it runs and go out again afterwards;
     otherwise the exchange sums zeros and "gradzatz-2" divides by a volume
     that never saw its neighbors' contributions.  The exchange's host_read()
     and host_write() do that for both arrays, copying only where host and
     device are separate memory. */
  mesh.points.gathscat(Ume::Comm::Op::SUM, point_volume);
  mesh.points.gathscat(Ume::Comm::Op::SUM, point_gradient);

  /* Ask again: the exchange wrote the host sides. */
  auto const d_summed_point_volume = Ume::device_read(point_volume);
  d_point_gradient = Ume::device_write(point_gradient);

  /*
    Divide by point control volume to get gradient.  If a point is on the outer
    perimeter of the mesh (POINT_TYPE=-1), subtract the outward normal component
    of the gradient using the point normals.
   */
  Kokkos::parallel_for(
      "gradzatz-2", Kokkos::RangePolicy<DevExecSpace>(0, pl),
      KOKKOS_LAMBDA(const int p) {
        if (point_type(p) > 0) {
          // Internal point
          d_point_gradient(p) /= d_summed_point_volume(p);
        } else if (point_type(p) == -1) {
          // Mesh boundary point
          double const ppdot = dotprod(d_point_gradient(p), point_normal(p));
          d_point_gradient(p) =
              (d_point_gradient(p) - point_normal(p) * ppdot) /
              d_summed_point_volume(p);
        }
      });

  mesh.points.scatter(point_gradient);
  /* The scatter wrote the host side; the zone gradient reads this. */
  auto const d_scattered_point_gradient = Ume::device_read(point_gradient);

  /* Accumulate the zone volume.  Note that we need to allocate a zone field for
     volume, as we are accumulating from corners */
  Kokkos::parallel_for(
      "gradzatz-3", Kokkos::RangePolicy<DevExecSpace>(0, num_local_corners),
      KOKKOS_LAMBDA(const int corner_idx) {
        if (corner_type(corner_idx) >= 1) {
          // Only operate on interior corners
          int const zone_idx = c_to_z_map(corner_idx);
          ume_atomic_add(&d_zone_volume(zone_idx), corner_volume(corner_idx));
        }
      });

  // Accumulate the zone-centered gradient
  auto const d_zone_gradient = Ume::device_write(zone_gradient);
  Kokkos::parallel_for(
      "gradzatz-4", Kokkos::RangePolicy<DevExecSpace>(0, num_local_corners),
      KOKKOS_LAMBDA(const int corner_idx) {
        if (corner_type(corner_idx) >=
            1) { //  continue; // Only operate on interior corners
          int const zone_idx = c_to_z_map(corner_idx);
          int const point_idx = c_to_p_map(corner_idx);
          double const c_z_vol_ratio =
              corner_volume(corner_idx) / d_zone_volume(zone_idx);
          ume_atomic_add(&d_zone_gradient(zone_idx),
              d_scattered_point_gradient(point_idx) * c_z_vol_ratio);
        }
      });

  mesh.zones.scatter(zone_gradient);
}

/* NOTE: this only executes on Host */
void gradzatp_invert(Ume::SOA_Idx::Mesh &mesh, DBLA_T const &zone_field,
    VEC3A_T &point_gradient) {
  auto const &csurf = mesh.ds->caccess_vec3a("corner_csurf");
  auto const &corner_volume = mesh.ds->caccess_dbla("corner_vol");
  auto const &point_normal = mesh.ds->caccess_vec3a("point_norm");
  auto const &p_to_c_map = mesh.ds->caccess_intrr("m:p>rc");
  auto const &c_to_z_map = mesh.ds->caccess_inta("m:c>z");
  auto const &point_type = mesh.points.mask;

  int const num_points = mesh.points.size();
  int const num_local_points = mesh.points.local_size();

  DBLV_T point_volume(num_points, 0.0);
  /* The output is an array, sized and zeroed on the host side, where this
     routine accumulates into it. */
  auto h_point_gradient = Ume::array_realloc_host(point_gradient, num_points);

  /* This routine runs on the host, so read the host sides of the map, the
     corner volume, the corner surface vectors and the point normals. */
  auto const h_c_to_z_map = Ume::host_read(c_to_z_map);
  auto const h_corner_volume = Ume::host_read(corner_volume);
  auto const h_csurf = Ume::host_read(csurf);
  auto const h_point_normal = Ume::host_read(point_normal);
  Kokkos::View<double *, HostSpace> h_point_volume(
      point_volume.data(), point_volume.size());
  auto const h_zone_field = Ume::host_read(zone_field);
  Kokkos::View<const short *, HostSpace> h_point_type(
      point_type.data(), point_type.size());

  Kokkos::parallel_for("gradzatp-ivt-1",
      Kokkos::RangePolicy<HostExecSpace>(0, num_local_points),
      [&](const int point_idx) {
        for (int const &corner_idx : p_to_c_map[point_idx]) {
          int const zone_idx = h_c_to_z_map(corner_idx);
          h_point_volume(point_idx) += h_corner_volume(corner_idx);
          h_point_gradient(point_idx) +=
              h_csurf(corner_idx) * h_zone_field(zone_idx);
        }
      });

  // check for gathscat in gradient.cc
  mesh.points.gathscat(Ume::Comm::Op::SUM, point_volume);
  mesh.points.gathscat(Ume::Comm::Op::SUM, point_gradient);
  /* Ask again: the exchange wrote the host side. */
  h_point_gradient = Ume::host_write(point_gradient);

  Kokkos::parallel_for("gradzatp-ivt-2",
      Kokkos::RangePolicy<HostExecSpace>(0, num_local_points),
      [&](const int point_idx) {
        if (h_point_type(point_idx) > 0) {
          // Internal point
          h_point_gradient(point_idx) =
              h_point_gradient(point_idx) / h_point_volume(point_idx);
        } else if (h_point_type(point_idx) == -1) {
          // Mesh boundary point
          double const ppdot =
              dotprod(h_point_gradient(point_idx), h_point_normal(point_idx));
          h_point_gradient(point_idx) = (h_point_gradient(point_idx) -
                                            h_point_normal(point_idx) * ppdot) /
              h_point_volume(point_idx);
        }
      });

  mesh.points.scatter(point_gradient);
}

/* NOTE: this only executes on Host */
void gradzatz_invert(Ume::SOA_Idx::Mesh &mesh, DBLA_T const &zone_field,
    VEC3A_T &zone_gradient, VEC3A_T &point_gradient) {
  auto const &z_to_c_map = mesh.ds->caccess_intrr("m:z>c");
  auto const &c_to_p_map = mesh.ds->caccess_inta("m:c>p");
  int const num_local_zones = mesh.zones.local_size();
  auto const &zone_type = mesh.zones.mask;
  auto const &corner_volume = mesh.ds->caccess_dbla("corner_vol");

  // Get the field gradient at each mesh point.
  gradzatp_invert(mesh, zone_field, point_gradient);
  /* The output is an array, sized and zeroed on the host side, where this
     routine accumulates into it. */
  auto const h_zone_gradient =
      Ume::array_realloc_host(zone_gradient, mesh.zones.size());

  Kokkos::View<const short *, HostSpace> h_zone_type(
      zone_type.data(), zone_type.size());
  /* This routine runs on the host, so read the host sides of the map and the
     corner volume. */
  auto const h_corner_volume = Ume::host_read(corner_volume);
  auto const h_c_to_p_map = Ume::host_read(c_to_p_map);
  auto const h_point_gradient = Ume::host_read(point_gradient);

  Kokkos::parallel_for("gradzatz-ivt",
      Kokkos::RangePolicy<HostExecSpace>(0, num_local_zones),
      [&](const int zone_idx) {
        if (h_zone_type(zone_idx) >= 1) {
          // Only operate on local interior zones
          // Accumulate the (local) zone volume
          double zone_volume{0.0}; // Only need a local volume
          for (int const &corner_idx : z_to_c_map[zone_idx]) {
            zone_volume += h_corner_volume(corner_idx);
          }

          for (int const &corner_idx : z_to_c_map[zone_idx]) {
            int const point_idx = h_c_to_p_map(corner_idx);
            double const c_z_vol_ratio =
                h_corner_volume(corner_idx) / zone_volume;
            h_zone_gradient(zone_idx) +=
                h_point_gradient(point_idx) * c_z_vol_ratio;
          }
        }
      });

  mesh.zones.scatter(zone_gradient);
}

namespace {

/* Write a line for each element of `entity` whose two gradients differ by more
   than `tol` in the L2 norm, or where either holds a NaN, and return how many.
   Any one component off by more than `tol` puts the norm past it, so a
   component-wise test would add nothing.  A NaN makes the norm NaN, and every
   comparison with a NaN is false: the test is `!(norm <= tol)` rather than
   `norm > tol` so that a NaN is reported, since a kernel that produced one is
   the result this check most has to show.  There is no early return for two
   equal gradients: on arrays `==` would compare the handles, not the
   contents. */
int report_entity_mismatches(std::ostream &os, int const mype,
    SOA_Idx::Entity const &entity, char const tag, std::string_view const label,
    VEC3A_T const &grad, VEC3A_T const &grad_invert, double const tol) {
  auto const h_grad = Ume::host_read(grad);
  auto const h_grad_invert = Ume::host_read(grad_invert);
  int found = 0;
  for (int i = 0; i < entity.size(); ++i) {
    if (!(vectormag(h_grad(i) - h_grad_invert(i)) <= tol)) {
      os << "PE" << mype << ' ' << label << ' ' << tag << i << ' '
         << entity.mask[i] << ": " << h_grad(i) << " vs. " << h_grad_invert(i)
         << '\n';
      ++found;
    }
  }
  return found;
}

void require_size_of(SOA_Idx::Entity const &entity, std::string_view const name,
    VEC3A_T const &gradient) {
  if (std::cmp_not_equal(Ume::field_size(gradient), entity.size()))
    throw std::invalid_argument(
        std::format("report_gradient_mismatches: {} has {} elements, and the "
                    "mesh has {}",
            name, Ume::field_size(gradient), entity.size()));
}

} // namespace

int report_gradient_mismatches(SOA_Idx::Mesh const &mesh,
    VEC3A_T const &zone_gradient, VEC3A_T const &zone_gradient_invert,
    VEC3A_T const &point_gradient, VEC3A_T const &point_gradient_invert,
    double const tol, std::ostream &os) {
  require_size_of(mesh.zones, "zone_gradient", zone_gradient);
  require_size_of(mesh.zones, "zone_gradient_invert", zone_gradient_invert);
  require_size_of(mesh.points, "point_gradient", point_gradient);
  require_size_of(mesh.points, "point_gradient_invert", point_gradient_invert);
  int const zones = report_entity_mismatches(os, mesh.mype, mesh.zones, 'Z',
      "zgrad != zgrad_invert", zone_gradient, zone_gradient_invert, tol);
  int const points = report_entity_mismatches(os, mesh.mype, mesh.points, 'P',
      "pgrad != pgrad_invert", point_gradient, point_gradient_invert, tol);
  return zones + points;
}

} // namespace Ume
