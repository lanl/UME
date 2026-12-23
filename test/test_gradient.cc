/*
  Copyright (c) 2023, Triad National Security, LLC. All rights reserved.

  This is open source software; you can redistribute it and/or modify it under
  the terms of the BSD-3 License. If software is modified to produce derivative
  works, such modified software should be clearly marked, so as not to confuse
  it with the version available from LANL. Full text of the BSD-3 License can be
  found in the LICENSE.md file, and the full assertion of copyright in the
  NOTICE.md file.
*/

#include "Ume/SOA_Idx_Mesh.hh"
#include "Ume/gradient.hh"
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {

using VEC3A_T = Ume::DS_Types::VEC3A_T;
using VEC3V_T = Ume::DS_Types::VEC3V_T;
using VEC3_T = Ume::DS_Types::VEC3_T;

constexpr double tol = 1e-6;

/* Two zones and three points, each with mask 1, on rank 7. */
void set_sizes(Ume::SOA_Idx::Mesh &mesh) {
  mesh.mype = 7;
  mesh.zones.resize(2, 2, 0);
  mesh.zones.mask.assign(2, 1);
  mesh.points.resize(3, 3, 0);
  mesh.points.mask.assign(3, 1);
}

//! A gradient array holding `values`, in its own allocation
VEC3A_T array_of(VEC3V_T const &values) {
  VEC3A_T a("gradient", values.size());
  std::ranges::copy(values, Ume::host_overwrite(a).data());
  return a;
}

} // namespace

TEST_CASE("gradient mismatches: equal gradients report nothing", "[gradient]") {
  Ume::SOA_Idx::Mesh mesh;
  set_sizes(mesh);
  VEC3V_T const zgrad(2, VEC3_T(1.0)), pgrad(3, VEC3_T(2.0));
  std::ostringstream os;
  CHECK(Ume::report_gradient_mismatches(mesh, array_of(zgrad), array_of(zgrad),
            array_of(pgrad), array_of(pgrad), tol, os) == 0);
  CHECK(os.str().empty());

  VEC3V_T pgrad_invert{pgrad};
  pgrad_invert[2][1] = 6.0;
  CHECK(Ume::report_gradient_mismatches(mesh, array_of(zgrad), array_of(zgrad),
            array_of(pgrad), array_of(pgrad_invert), tol, os) == 1);
}

TEST_CASE("gradient mismatches: a difference within the tolerance passes",
    "[gradient]") {
  Ume::SOA_Idx::Mesh mesh;
  set_sizes(mesh);
  VEC3V_T const zgrad(2, VEC3_T(1.0)), pgrad(3, VEC3_T(2.0));
  VEC3V_T zgrad_invert{zgrad};
  zgrad_invert[1][0] += 0.5 * tol;
  std::ostringstream os;
  CHECK(Ume::report_gradient_mismatches(mesh, array_of(zgrad),
            array_of(zgrad_invert), array_of(pgrad), array_of(pgrad), tol,
            os) == 0);
  CHECK(os.str().empty());

  zgrad_invert[1][0] += tol;
  CHECK(Ume::report_gradient_mismatches(mesh, array_of(zgrad),
            array_of(zgrad_invert), array_of(pgrad), array_of(pgrad), tol,
            os) == 1);
}

TEST_CASE(
    "gradient mismatches: zones and points are both counted", "[gradient]") {
  Ume::SOA_Idx::Mesh mesh;
  set_sizes(mesh);
  VEC3V_T const zgrad(2, VEC3_T(1.0)), pgrad(3, VEC3_T(2.0));
  VEC3V_T zgrad_invert{zgrad}, pgrad_invert{pgrad};
  zgrad_invert[1][0] = 4.0;
  pgrad_invert[0][2] = 5.0;
  pgrad_invert[2][1] = 6.0;
  std::ostringstream os;
  CHECK(Ume::report_gradient_mismatches(mesh, array_of(zgrad),
            array_of(zgrad_invert), array_of(pgrad), array_of(pgrad_invert),
            tol, os) == 3);
  CHECK(os.str() ==
      "PE7 zgrad != zgrad_invert Z1 1: <1, 1, 1> vs. <4, 1, 1>\n"
      "PE7 pgrad != pgrad_invert P0 1: <2, 2, 2> vs. <2, 2, 5>\n"
      "PE7 pgrad != pgrad_invert P2 1: <2, 2, 2> vs. <2, 6, 2>\n");
}

TEST_CASE("gradient mismatches: a NaN in both gradients is a mismatch",
    "[gradient]") {
  Ume::SOA_Idx::Mesh mesh;
  set_sizes(mesh);
  VEC3V_T const zgrad(2, VEC3_T(1.0));
  VEC3V_T pgrad(3, VEC3_T(2.0));
  pgrad[1] = VEC3_T(std::numeric_limits<double>::quiet_NaN());
  VEC3V_T const pgrad_invert{pgrad};
  std::ostringstream os;
  CHECK(Ume::report_gradient_mismatches(mesh, array_of(zgrad), array_of(zgrad),
            array_of(pgrad), array_of(pgrad_invert), tol, os) == 1);
  CHECK(os.str().starts_with("PE7 pgrad != pgrad_invert P1 1: "));

  /* The same array as both gradients: nothing may skip the elements because
     the two are one handle. */
  VEC3A_T const zgrad_array = array_of(zgrad), pgrad_array = array_of(pgrad);
  std::ostringstream same;
  CHECK(Ume::report_gradient_mismatches(mesh, zgrad_array, zgrad_array,
            pgrad_array, pgrad_array, tol, same) == 1);
}

TEST_CASE("gradient mismatches: a gradient of the wrong size is refused",
    "[gradient]") {
  Ume::SOA_Idx::Mesh mesh;
  set_sizes(mesh);
  VEC3V_T const zgrad(2, VEC3_T(1.0)), pgrad(3, VEC3_T(2.0));
  VEC3V_T const short_zgrad(1, VEC3_T(1.0)), long_pgrad(4, VEC3_T(2.0));
  std::ostringstream os;
  CHECK_THROWS_AS(
      Ume::report_gradient_mismatches(mesh, array_of(short_zgrad),
          array_of(zgrad), array_of(pgrad), array_of(pgrad), tol, os),
      std::invalid_argument);
  CHECK_THROWS_AS(
      Ume::report_gradient_mismatches(mesh, array_of(zgrad),
          array_of(short_zgrad), array_of(pgrad), array_of(pgrad), tol, os),
      std::invalid_argument);
  CHECK_THROWS_AS(
      Ume::report_gradient_mismatches(mesh, array_of(zgrad), array_of(zgrad),
          array_of(long_pgrad), array_of(pgrad), tol, os),
      std::invalid_argument);
  /* The zones differ here, and still nothing is written: every size is
     checked before the first line. */
  VEC3V_T const other_zgrad(2, VEC3_T(9.0));
  CHECK_THROWS_AS(Ume::report_gradient_mismatches(mesh, array_of(zgrad),
                      array_of(other_zgrad), array_of(pgrad),
                      array_of(long_pgrad), tol, os),
      std::invalid_argument);
  CHECK(os.str().empty());
}
