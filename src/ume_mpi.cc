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
  \file ume_mpi.cc

  This is an example of MPI-based driver that reads one partition of an Ume
  binary mesh into each rank, and then performs (and tests) a gradient
  operation.

  Note that there must be as many *.ume files as there are MPI ranks, and they
  should have filenames of the form '<basename>.<pe>.ume', where <basename> is
  an arbitray string provided on the command line, and <pe> is a rank number
  with a printf format of "%05d" (zero-filled, five digits)

  With the environment variable UME_CHECKSUMS set to anything but "" or "0",
  each rank prints a line per output of the run -- the two gradient pairs and
  the face areas -- once every timed section is over, so that the host reads
  they take do not count against any timing:

      checksum PE<pe> <output> n=<count> sum=<weighted sum> hash=<hex>

  `sum` adds every element (a Vec3 as x + 2y + 3z) in long double; `hash` is
  a 64-bit FNV-1a over the elements' bit patterns in index order.  These are
  how a change that moves data between ranks or between host and device is
  checked against the code before it: the driver's gradient comparison checks
  one computation against another on the same data, and cannot see an
  exchange that left every rank with the same wrong answer.

  Only a deterministic run can be compared bit for bit, by `hash` or by
  `sum`: the same build and rank count, and no atomic or reduction whose
  order varies from run to run -- one host thread (OMP_NUM_THREADS=1), and
  no GPU, whose atomics carry no ordering guarantee.  Otherwise compare `sum`
  within a tolerance, and only where it does not cancel: a sum near zero next
  to elements of order one carries none of their digits.
*/

#include "Ume/Comm_MPI.hh"
#include "Ume/SOA_Idx_Mesh.hh"
#include "Ume/Timer.hh"
#include "Ume/face_area.hh"
#include "Ume/gradient.hh"
#include "Ume/process_mgmt.hh"
#include "Ume/renumbering.hh"
#include "Ume/utils.hh"
#include <algorithm>
#include <bit>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <format>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

using Mesh = Ume::SOA_Idx::Mesh;
using DBLV_T = typename Ume::DS_Types::DBLV_T;
using DBLA_T = typename Ume::DS_Types::DBLA_T;
using VEC3V_T = typename Ume::DS_Types::VEC3V_T;
using VEC3A_T = typename Ume::DS_Types::VEC3A_T;
using VEC3_T = typename Ume::DS_Types::VEC3_T;

namespace {

bool read_mesh(char const *const basename, int const mype, Mesh &mesh);
// Unused: its call in main is commented out.
[[maybe_unused]] bool test_point_gathscat(Mesh &mesh);
void check_gradzatz_diffs(Mesh const &mesh, int const &centered_zone_index,
    VEC3A_T const &zgrad, VEC3A_T const &zgrad_invert, VEC3A_T const &pgrad,
    VEC3A_T const &pgrad_invert);
void report_gradient_mismatches(int const mype,
    Ume::SOA_Idx::Entity const &entity, char const tag, std::string_view label,
    VEC3A_T const &grad, VEC3A_T const &grad_invert, double const tol);
bool checksums_requested();
template <class Field>
void print_checksum(int const mype, char const *const name, Field const &field);

} // namespace

/*! The body of ume_mpi.
    This is kept separate from main() so that the Mesh is destroyed before
    Ume::finalize() runs: a Mesh owns Kokkos views, which must be released
    while Kokkos is still initialized. */
static int run(int argc, char *argv[], Ume::Comm::MPI &comm) {
  constexpr std::string_view usage{"Usage: ume_mpi <basename> [-i <count>]"};

  /* After Ume::initialize, which takes argc by reference and strips the
     --kokkos-* arguments: `ume_mpi --kokkos-num-threads=4` has a basename
     before that call and none after it. */
  if (argc < 2) {
    if (comm.pe() == 0)
      std::cerr << usage << std::endl;
    comm.abort("no mesh basename was given");
    return EXIT_FAILURE; // not reached; abort() is not declared [[noreturn]]
  }

  /* Everything after the basename has to be "-i <count>".  Checked before the
     mesh is read, so that a mistyped command line fails before a read that can
     take minutes rather than after it. */
  size_t ic = 1; // iteration count when -i is not given
  if (argc > 2) {
    std::string_view const flag{argv[2]};
    std::string problem;
    if (flag != "-i")
      problem = std::format("unexpected argument \"{}\"", flag);
    else if (argc == 3)
      problem = "-i needs an iteration count";
    else if (argc > 4)
      problem = std::format("unexpected argument \"{}\"", argv[4]);
    if (!problem.empty()) {
      if (comm.pe() == 0)
        std::cerr << "ume_mpi: " << problem << '\n' << usage << std::endl;
      comm.abort("invalid arguments");
      return EXIT_FAILURE; // not reached; abort() is not declared [[noreturn]]
    }

    /* from_chars into a size_t refuses a sign, so "-1" is an error rather
       than SIZE_MAX iterations, and the whole argument has to be the number. */
    std::string_view const arg{argv[3]};
    auto const [end, ec] =
        std::from_chars(arg.data(), arg.data() + arg.size(), ic);
    if (ec != std::errc{} || end != arg.data() + arg.size()) {
      if (comm.pe() == 0)
        std::cerr << "ume_mpi: the iteration count after -i has to be a "
                     "non-negative integer, got \""
                  << arg << '"' << std::endl;
      comm.abort("invalid iteration count");
      return EXIT_FAILURE; // not reached; abort() is not declared [[noreturn]]
    }
  }

  /* Create a mesh instance and attach the communicator to the mesh. */
  Mesh mesh;
  mesh.comm = &comm;

  if (comm.pe() == 0)
    std::cout << "Initializing mesh..." << std::endl;

  /* Read the data file.  A rank that cannot read its partition has to take the
     whole job down: returning here would leave the other ranks waiting in the
     gathscat below, which hangs, or is killed by the launcher, rather than
     fails. */
  if (!read_mesh(argv[1], comm.pe(), mesh)) {
    comm.abort("this rank could not read its mesh file");
    return EXIT_FAILURE; // not reached; abort() is not declared [[noreturn]]
  }

  /* This allows us to attach a debugger to a single rank specified in the
     UME_DEBUG_RANK environment variable. */
  Ume::debug_attach_point(comm.pe());

  /*
  if (test_point_gathscat(mesh)) {
    std::cout << comm.id() << ": test_point_gathscat PASS" << std::endl;
  } else {
    std::cout << comm.id() << ": test_point_gathscat FAIL" << std::endl;
  }
  */

  if (comm.pe() == 0)
    std::cout << "Creating zone field..." << std::endl;

  /* Find an interior local zone to set a value in. NOTE zone types
   * -1: exterior zone
   *  0: null zone or parallel ghost zone (halo)
   *  1: interior zone
   *
   * Take the middle of the interior zones rather than scanning upward from
   * the middle of the whole zone range: where the interior zones sit is a
   * property of the mesh generator, not something a driver can assume.  A
   * generator that appends every boundary zone after every real one, on a
   * rank where boundary zones are at least half of the local zones, leaves the
   * upper half of the rank's range entirely mask == -1, and the scan runs off
   * the end -- leaving czi == local_size(), which asserts in a Debug build and
   * in a Release build spikes a ghost zone, or writes past `zfield` entirely on
   * a rank that has no ghosts. */
  auto const &kztyp = mesh.zones.mask;
  int const zl = mesh.zones.local_size();
  auto const is_interior = [](short const mask) { return mask >= 1; };
  auto const num_interior =
      std::ranges::count_if(kztyp.begin(), kztyp.begin() + zl, is_interior);
  if (num_interior == 0) {
    /* One rank returning while the others wait in a gathscat would hang the
       job, so this has to take the whole job down.  The partitioning allows a
       rank with no zones, but this driver seeds its gradient in an interior
       zone of every rank. */
    comm.abort("this rank holds no interior zones: ume_mpi cannot run an "
               "over-decomposed mesh, since every rank needs an interior "
               "zone to seed its gradient in");
    return EXIT_FAILURE; // not reached; abort() is not declared [[noreturn]]
  }

  /* The middle interior zone, located by counting rather than by building the
     list of them: on a production rank that list would be millions of ints,
     held only to read one of them. */
  int czi = -1;
  for (int z = 0, seen = 0; z < zl; ++z) {
    if (is_interior(kztyp[z]) && seen++ == num_interior / 2) {
      czi = z;
      break;
    }
  }
  assert(czi >= 0);

  /* Create a zone-field that is everywhere zero but in the centered
   * zone at index czi. */
  DBLA_T zfield("zfield", mesh.zones.size());
  Ume::host_write(zfield)(czi) = 100000.0;

  if (comm.pe() == 0)
    std::cout << "Computing zone-centered gradient..." << std::endl;

  /* Do a parallel zone-centered gradient computation on that field.
   * Here we run the computation once to initialize mesh structures
   * and time only the second run. We then run the same computations
   * using inverted connectivities. */
  VEC3A_T pgrad("pgrad", 0), zgrad("zgrad", 0);
  Ume::Timer orig_time;
  Ume::gradzatz(mesh, zfield, zgrad, pgrad);
  orig_time.start();
  for (size_t i = 0; i < ic; i++) {
    Ume::gradzatz(mesh, zfield, zgrad, pgrad);
  }
  orig_time.stop();

  VEC3A_T pgrad_invert("pgrad_invert", 0), zgrad_invert("zgrad_invert", 0);
  Ume::Timer invert_time;
  Ume::gradzatz_invert(mesh, zfield, zgrad_invert, pgrad_invert);
  invert_time.start();
  for (size_t i = 0; i < ic; i++) {
    Ume::gradzatz_invert(mesh, zfield, zgrad_invert, pgrad_invert);
  }
  invert_time.stop();

  if (comm.pe() == 0) {
    std::cout << "Original algorithm took: " << orig_time.seconds() << "s\n";
    std::cout << "Inverted algorithm took: " << invert_time.seconds() << "s\n";
    std::cout << "Checking gradient result..." << std::endl;
  }

  /* Double check that the gradients are non-zero where we expect */
  check_gradzatz_diffs(mesh, czi, zgrad, zgrad_invert, pgrad, pgrad_invert);

  if (comm.pe() == 0)
    std::cout << "Computing face areas..." << std::endl;

  /* Do a face area computation on the mesh making use of the MPI comm
   * stencil. First create a result vector and initialize to an
   * impossible value. */
  DBLV_T face_area(mesh.faces.size(), -100000.0);
  Ume::Timer face_time;
  Ume::calc_face_area(mesh, face_area);
  face_time.start();
  for (size_t i = 0; i < ic; i++) {
    Ume::calc_face_area(mesh, face_area);
  }
  face_time.stop();

  if (comm.pe() == 0)
    std::cout << "Face area computation took: " << face_time.seconds() << "s\n";

  if (mesh.ivtag >= UME_VERSION_2) {
    if (comm.pe() == 0)
      std::cout << "Renumbering mesh entities..." << std::endl;

    if (mesh.dump_iotas) {
      Ume::Timer renumber_time;
      Ume::renumber_mesh(mesh);
      renumber_time.start();
      for (size_t i = 0; i < ic; i++) {
        Ume::renumber_mesh(mesh);
      }
      renumber_time.stop();

      if (comm.pe() == 0)
        std::cout << "Renumbering algorithm took: " << renumber_time.seconds()
                  << "s\n";
    } else {
      if (comm.pe() == 0)
        std::cout << "Iotas must be present in the mesh for renumbering."
                  << " Skipping renumbering..." << std::endl;
    }
  }

  /* After every timed section: on the host, these read the outputs, which
     for an array field would sync it. */
  if (checksums_requested()) {
    print_checksum(comm.pe(), "zgrad", zgrad);
    print_checksum(comm.pe(), "pgrad", pgrad);
    print_checksum(comm.pe(), "zgrad_invert", zgrad_invert);
    print_checksum(comm.pe(), "pgrad_invert", pgrad_invert);
    print_checksum(comm.pe(), "face_area", face_area);
  }

  if (comm.pe() == 0)
    std::cout << "Done." << std::endl;

  return EXIT_SUCCESS;
}

int main(int argc, char *argv[]) {
  /* Initialize MPI and instantiate the MPI Transport. */
  Ume::Comm::MPI comm(&argc, &argv);

  /* Initialize Kokkos and the memory pool. This should happen right
   * after the call to MPI_Init for best performance. */
  Ume::initialize(argc, argv);

  int const retval = run(argc, argv, comm);

  Ume::finalize();
  comm.stop();
  return retval;
}

namespace {

bool read_mesh(char const *const basename, int const mype, Mesh &mesh) {
  std::string const fname = Ume::mesh_filename(basename, mype);
  std::ifstream is(fname);
  if (!is) {
    std::cerr << "Unable to open file \"" << fname << "\" for reading."
              << std::endl;
    return false;
  }
  mesh.read(is);
  is.close();
  if (!is) {
    std::cerr << "Unable to read a mesh from file \"" << fname << "\"."
              << std::endl;
    return false;
  }
  return true;
}

bool test_point_gathscat(Mesh &mesh) {
  int const mype = mesh.comm->id();

  /* Initialize an integer field to the value 10 everywhere except:
   *   a copy = -1
   *   a source = the number of copies of this entity
   * A sum will set the source to zero, which should then get scattered
   * out to the copies. */
  int const background_val = 100;
  typename Ume::DS_Types::INTV_T int_field(mesh.points.size(), background_val);

  for (auto const &n : mesh.points.myCpys) {
    for (auto const &e : n.elements) {
      assert(int_field[e] == background_val);
      int_field[e] = -1;
    }
  }

  /* We're "pre-summing" the source counts so that we can check that
   * the source values in the int_field are set to the background
   * value. */
  std::map<int, int> src_counts;
  for (auto const &n : mesh.points.mySrcs) {
    for (auto const &e : n.elements) {
      auto [it, success] = src_counts.insert(std::make_pair(e, 0));
      it->second += 1;
    }
  }

  for (auto const &s : src_counts) {
    assert(int_field[s.first] == background_val);
    int_field[s.first] = s.second;
  }

  bool result = true;

  mesh.points.gathscat(Ume::Comm::Op::SUM, int_field);
  for (int i = 0; i < mesh.points.local_size(); ++i) {
    if (mesh.points.comm_type[i] == Ume::SOA_Idx::Entity::INTERNAL) {
      if (int_field[i] != background_val) {
        std::cout << "Rank " << mype << " expecting int_field[" << i
                  << "] == " << background_val << ", got " << int_field[i]
                  << '\n';
        result = false;
      }
    } else if (mesh.points.comm_type[i] == Ume::SOA_Idx::Entity::SOURCE ||
        mesh.points.comm_type[i] == Ume::SOA_Idx::Entity::COPY) {
      if (int_field[i] != 0) {
        std::cout << "Rank " << mype << " expecting int_field[" << i
                  << "] == 0, got " << int_field[i] << '\n';
        result = false;
      }
    }
  }

  return result;
}

void check_gradzatz_diffs(Mesh const &mesh, int const &centered_zone_index,
    VEC3A_T const &zgrad, VEC3A_T const &zgrad_invert, VEC3A_T const &pgrad,
    VEC3A_T const &pgrad_invert) {
  auto const &kztyp = mesh.zones.mask;

  constexpr double tol = 1e-6;
  report_gradient_mismatches(mesh.mype, mesh.zones, 'Z',
      "zgrad != zgrad_invert", zgrad, zgrad_invert, tol);
  report_gradient_mismatches(mesh.mype, mesh.points, 'P',
      "pgrad != pgrad_invert", pgrad, pgrad_invert, tol);

  auto const &z2pz = mesh.ds->caccess_intrr("m:z>pz");
  auto const &z2p = mesh.ds->caccess_intrr("m:z>p");
  auto const &kptyp = mesh.points.mask;
  auto const h_zgrad = Ume::host_read(zgrad);
  auto const h_pgrad = Ume::host_read(pgrad);
  std::vector<int> grad_zones;
  for (int z = 0; z < mesh.zones.size(); ++z) {
    if (z == centered_zone_index || kztyp[z] < 1)
      continue;
    if (h_zgrad(z) != 0.0)
      grad_zones.push_back(z);
  }

  std::vector<int> grad_points;
  for (int p = 0; p < mesh.points.size(); ++p) {
    if (kptyp[p] > 0 && h_pgrad(p) != 0.0)
      grad_points.push_back(p);
  }

  std::sort(grad_zones.begin(), grad_zones.end());
  std::sort(grad_points.begin(), grad_points.end());
  std::vector<int> diff;
  std::ranges::set_difference(
      grad_zones, z2pz[centered_zone_index], std::back_inserter(diff));
  if (!diff.empty()) {
    std::cout << "PE" << mesh.mype << " zone diff " << diff.size() << " found "
              << grad_zones.size() << " expected "
              << z2pz.size(centered_zone_index) << '\n';
  }

  diff.clear();
  std::ranges::set_difference(
      grad_points, z2p[centered_zone_index], std::back_inserter(diff));
  if (!diff.empty()) {
    std::cout << "PE" << mesh.mype << " pt diff " << diff.size() << " found "
              << grad_points.size() << " expected "
              << z2p.size(centered_zone_index) << '\n';
  }
}

/* Print each element of `entity` whose two gradients differ by more than `tol`
   in the L2 norm, or where either holds a NaN.  Any one component off by more
   than `tol` puts the norm past it, so a component-wise test would add nothing.
   A NaN makes the norm NaN, and every comparison with a NaN is false: the test
   is `!(norm <= tol)` rather than `norm > tol` so that a NaN is reported, since
   a kernel that produced one is the result this check most has to show.
   There is no early return for two equal gradients: on arrays `==` would
   compare the handles, not the contents. */
void report_gradient_mismatches(int const mype,
    Ume::SOA_Idx::Entity const &entity, char const tag, std::string_view label,
    VEC3A_T const &grad, VEC3A_T const &grad_invert, double const tol) {
  auto const h_grad = Ume::host_read(grad);
  auto const h_grad_invert = Ume::host_read(grad_invert);
  for (int i = 0; i < entity.size(); ++i) {
    if (!(Ume::vectormag(h_grad(i) - h_grad_invert(i)) <= tol)) {
      std::cout << "PE" << mype << ' ' << label << ' ' << tag << i << ' '
                << entity.mask[i] << ": " << h_grad(i) << " vs. "
                << h_grad_invert(i) << '\n';
    }
  }
}

/* Whether UME_CHECKSUMS asks for the per-rank checksums of the outputs: set
   to anything but "" or "0". */
bool checksums_requested() {
  char const *const value = std::getenv("UME_CHECKSUMS");
  return value != nullptr && *value != '\0' && std::string_view{value} != "0";
}

/* The components of an output element, for the checksums: a scalar output
   has one, a Vec3 output three. */
constexpr int num_components(double) { return 1; }
constexpr int num_components(VEC3_T const &) { return 3; }
double component(double const v, int) { return v; }
double component(VEC3_T const &v, int const k) { return v[k]; }

/* Print rank `mype`'s checksum line for the output `field`: its element
   count, its weighted sum and a hash of its bit patterns (see the file
   comment).  The whole line is written with one call, so that the ranks'
   lines cannot interleave.  host_read() makes this work for an array field
   as well as a std::vector one. */
template <class Field>
void print_checksum(
    int const mype, char const *const name, Field const &field) {
  auto const h = Ume::host_read(field);
  std::size_t const n = Ume::field_size(field);
  long double sum = 0.0L;
  std::uint64_t hash = 0xcbf29ce484222325ULL; // FNV-1a offset basis
  for (std::size_t i = 0; i < n; ++i) {
    auto const &e = h[i];
    for (int k = 0; k < num_components(e); ++k) {
      double const c = component(e, k);
      sum += static_cast<long double>(k + 1) * c;
      auto bits = std::bit_cast<std::uint64_t>(c);
      for (int b = 0; b < 8; ++b, bits >>= 8) {
        hash ^= bits & 0xffU;
        hash *= 0x100000001b3ULL; // FNV-1a prime
      }
    }
  }
  std::string const line = std::format("checksum PE{} {} n={} sum={:.17g} "
                                       "hash={:016x}\n",
      mype, name, n, static_cast<double>(sum), hash);
  std::fputs(line.c_str(), stdout);
  std::fflush(stdout);
}

} // namespace
