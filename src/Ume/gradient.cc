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
using VEC3V_T = DS_Types::VEC3V_T;
using VEC3_T = DS_Types::VEC3_T;

void gradzatz(Ume::SOA_Idx::Mesh &mesh, DBLV_T const &zone_field,
    VEC3V_T &zone_gradient, VEC3V_T &point_gradient) {
  auto const &c_to_z_map = mesh.ds->caccess_intv("m:c>z");
  auto const &c_to_p_map = mesh.ds->caccess_intv("m:c>p");
  int const num_local_corners = mesh.corners.local_size();
  auto const &corner_type = mesh.corners.mask;
  auto const &corner_volume = mesh.ds->caccess_dblv("corner_vol");
  auto const &csurf = mesh.ds->caccess_vec3v("corner_csurf");
  auto const &point_normal = mesh.ds->caccess_vec3v("point_norm");
  auto const &point_type = mesh.points.mask;

  int const pll = mesh.points.size();
  int const pl = mesh.points.local_size();
  int const cl = mesh.corners.local_size();

  DBLV_T point_volume(pll, 0.0);
  point_gradient.assign(pll, VEC3_T(0.0));

  DBLV_T zone_volume(mesh.zones.size(), 0.0);
  zone_gradient.assign(mesh.zones.size(), VEC3_T(0.0));

  Kokkos::View<Vec3 *, HostSpace> h_point_gradient(
      point_gradient.data(), point_gradient.size());
  Kokkos::View<const int *, HostSpace> h_c_to_z_map(
      c_to_z_map.data(), c_to_z_map.size());
  Kokkos::View<const double *, HostSpace> h_corner_volume(
      corner_volume.data(), corner_volume.size());
  Kokkos::View<const double *, HostSpace> h_zone_field(
      zone_field.data(), zone_field.size());
  Kokkos::View<const int *, HostSpace> h_c_to_p_map(
      c_to_p_map.data(), c_to_p_map.size());
  Kokkos::View<const short *, HostSpace> h_corner_type(
      corner_type.data(), corner_type.size());
  Kokkos::View<Vec3 *, HostSpace> h_zone_gradient(
      zone_gradient.data(), zone_gradient.size());
  Kokkos::View<double *, HostSpace> h_zone_volume(
      zone_volume.data(), zone_volume.size());
  Kokkos::View<const Vec3 *, HostSpace> h_point_normal(
      point_normal.data(), point_normal.size());
  Kokkos::View<double *, HostSpace> h_point_volume(
      point_volume.data(), point_volume.size());
  Kokkos::View<const Vec3 *, HostSpace> h_csurf(csurf.data(), csurf.size());
  Kokkos::View<const short *, HostSpace> h_point_type(
      point_type.data(), point_type.size());

  auto d_point_gradient =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_point_gradient);
  auto d_c_to_z_map =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_c_to_z_map);
  auto d_corner_volume =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_corner_volume);
  auto d_zone_field =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_zone_field);

  auto d_c_to_p_map =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_c_to_p_map);
  auto d_corner_type =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_corner_type);
  auto d_zone_gradient =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_zone_gradient);
  auto d_zone_volume =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_zone_volume);

  auto d_point_type =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_point_type);
  auto d_point_volume =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_point_volume);
  auto d_point_normal =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_point_normal);
  auto d_csurf =
      Kokkos::create_mirror_view_and_copy(DevExecMemSpace(), h_csurf);

  Kokkos::parallel_for(
      "gradzatz-1", Kokkos::RangePolicy<DevExecSpace>(0, cl),
      KOKKOS_LAMBDA(const int c) {
        if (d_corner_type(c) >= 1) {
          // Only operate on interior corners
          int const z = d_c_to_z_map(c);
          int const p = d_c_to_p_map(c);
          ume_atomic_add(&d_point_volume(p), d_corner_volume(c));
          ume_atomic_add(&d_point_gradient(p), d_csurf(c) * d_zone_field(z));
        }
      });

  /* gathscat works on the host vectors, so "gradzatz-1"'s accumulation has to
     come back from the device before it runs and go out again afterwards;
     otherwise the exchange sums zeros and "gradzatz-2" divides by a volume
     that never saw its neighbors' contributions.  Where host and device
     memory alias, these copies are no-ops. */
  Kokkos::deep_copy(h_point_volume, d_point_volume);
  Kokkos::deep_copy(h_point_gradient, d_point_gradient);

  mesh.points.gathscat(Ume::Comm::Op::SUM, point_volume);
  mesh.points.gathscat(Ume::Comm::Op::SUM, point_gradient);

  Kokkos::deep_copy(d_point_volume, h_point_volume);
  Kokkos::deep_copy(d_point_gradient, h_point_gradient);

  /*
    Divide by point control volume to get gradient.  If a point is on the outer
    perimeter of the mesh (POINT_TYPE=-1), subtract the outward normal component
    of the gradient using the point normals.
   */
  Kokkos::parallel_for(
      "gradzatz-2", Kokkos::RangePolicy<DevExecSpace>(0, pl),
      KOKKOS_LAMBDA(const int p) {
        if (d_point_type(p) > 0) {
          // Internal point
          d_point_gradient(p) /= d_point_volume(p);
        } else if (d_point_type(p) == -1) {
          // Mesh boundary point
          double const ppdot = dotprod(d_point_gradient(p), d_point_normal(p));
          d_point_gradient(p) =
              (d_point_gradient(p) - d_point_normal(p) * ppdot) /
              d_point_volume(p);
        }
      });

  Kokkos::deep_copy(h_point_gradient, d_point_gradient);

  mesh.points.scatter(point_gradient);

  Kokkos::deep_copy(d_point_gradient, h_point_gradient);

  /* Accumulate the zone volume.  Note that we need to allocate a zone field for
     volume, as we are accumulating from corners */
  Kokkos::parallel_for(
      "gradzatz-3", Kokkos::RangePolicy<DevExecSpace>(0, num_local_corners),
      KOKKOS_LAMBDA(const int corner_idx) {
        if (d_corner_type(corner_idx) >= 1) {
          // Only operate on interior corners
          int const zone_idx = d_c_to_z_map(corner_idx);
          ume_atomic_add(&d_zone_volume(zone_idx), d_corner_volume(corner_idx));
        }
      });

  // Accumulate the zone-centered gradient
  Kokkos::parallel_for(
      "gradzatz-4", Kokkos::RangePolicy<DevExecSpace>(0, num_local_corners),
      KOKKOS_LAMBDA(const int corner_idx) {
        if (d_corner_type(corner_idx) >=
            1) { //  continue; // Only operate on interior corners
          int const zone_idx = d_c_to_z_map(corner_idx);
          int const point_idx = d_c_to_p_map(corner_idx);
          double const c_z_vol_ratio =
              d_corner_volume(corner_idx) / d_zone_volume(zone_idx);
          ume_atomic_add(&d_zone_gradient(zone_idx),
              d_point_gradient(point_idx) * c_z_vol_ratio);
        }
      });

  Kokkos::deep_copy(h_zone_gradient, d_zone_gradient);

  mesh.zones.scatter(zone_gradient);
}

/* NOTE: this only executes on Host */
void gradzatp_invert(Ume::SOA_Idx::Mesh &mesh, DBLV_T const &zone_field,
    VEC3V_T &point_gradient) {
  auto const &csurf = mesh.ds->caccess_vec3v("corner_csurf");
  auto const &corner_volume = mesh.ds->caccess_dblv("corner_vol");
  auto const &point_normal = mesh.ds->caccess_vec3v("point_norm");
  auto const &p_to_c_map = mesh.ds->caccess_intrr("m:p>rc");
  auto const &c_to_z_map = mesh.ds->caccess_intv("m:c>z");
  auto const &point_type = mesh.points.mask;

  int const num_points = mesh.points.size();
  int const num_local_points = mesh.points.local_size();

  DBLV_T point_volume(num_points, 0.0);
  point_gradient.assign(num_points, VEC3_T(0.0));

  Kokkos::View<const int *, HostSpace> h_c_to_z_map(
      c_to_z_map.data(), c_to_z_map.size());
  Kokkos::View<const double *, HostSpace> h_corner_volume(
      corner_volume.data(), corner_volume.size());
  Kokkos::View<double *, HostSpace> h_point_volume(
      point_volume.data(), point_volume.size());
  Kokkos::View<Vec3 *, HostSpace> h_point_gradient(
      point_gradient.data(), point_gradient.size());
  Kokkos::View<const Vec3 *, HostSpace> h_csurf(csurf.data(), csurf.size());
  Kokkos::View<const double *, HostSpace> h_zone_field(
      zone_field.data(), zone_field.size());
  Kokkos::View<const Vec3 *, HostSpace> h_point_normal(
      point_normal.data(), point_normal.size());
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
void gradzatz_invert(Ume::SOA_Idx::Mesh &mesh, DBLV_T const &zone_field,
    VEC3V_T &zone_gradient, VEC3V_T &point_gradient) {
  auto const &z_to_c_map = mesh.ds->caccess_intrr("m:z>c");
  auto const &c_to_p_map = mesh.ds->caccess_intv("m:c>p");
  int const num_local_zones = mesh.zones.local_size();
  auto const &zone_type = mesh.zones.mask;
  auto const &corner_volume = mesh.ds->caccess_dblv("corner_vol");

  // Get the field gradient at each mesh point.
  gradzatp_invert(mesh, zone_field, point_gradient);
  zone_gradient.assign(mesh.zones.size(), VEC3_T(0.0));

  Kokkos::View<const short *, HostSpace> h_zone_type(
      zone_type.data(), zone_type.size());
  Kokkos::View<const double *, HostSpace> h_corner_volume(
      corner_volume.data(), corner_volume.size());
  Kokkos::View<const int *, HostSpace> h_c_to_p_map(
      c_to_p_map.data(), c_to_p_map.size());
  Kokkos::View<Vec3 *, HostSpace> h_zone_gradient(
      zone_gradient.data(), zone_gradient.size());
  Kokkos::View<Vec3 *, HostSpace> h_point_gradient(
      point_gradient.data(), point_gradient.size());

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
   the result this check most has to show.  The early return does not hide one
   either: a NaN compares unequal to itself, so two gradient vectors holding one
   are never `==`. */
int report_entity_mismatches(std::ostream &os, int const mype,
    SOA_Idx::Entity const &entity, char const tag, std::string_view const label,
    VEC3V_T const &grad, VEC3V_T const &grad_invert, double const tol) {
  if (grad == grad_invert)
    return 0;
  int found = 0;
  for (int i = 0; i < entity.size(); ++i) {
    if (!(vectormag(grad[i] - grad_invert[i]) <= tol)) {
      os << "PE" << mype << ' ' << label << ' ' << tag << i << ' '
         << entity.mask[i] << ": " << grad[i] << " vs. " << grad_invert[i]
         << '\n';
      ++found;
    }
  }
  return found;
}

void require_size_of(SOA_Idx::Entity const &entity, std::string_view const name,
    VEC3V_T const &gradient) {
  if (std::cmp_not_equal(gradient.size(), entity.size()))
    throw std::invalid_argument(
        std::format("report_gradient_mismatches: {} has {} elements, and the "
                    "mesh has {}",
            name, gradient.size(), entity.size()));
}

} // namespace

int report_gradient_mismatches(SOA_Idx::Mesh const &mesh,
    VEC3V_T const &zone_gradient, VEC3V_T const &zone_gradient_invert,
    VEC3V_T const &point_gradient, VEC3V_T const &point_gradient_invert,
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
