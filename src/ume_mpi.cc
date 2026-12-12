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

  ### Comparing a partitioned run against a serial one

  A one-rank partition is the mesh it came from, so
  `mpiexec -n 1 ume_mpi --dump-grad ref` is the serial answer.  The reference
  records its field and, for `spike`, the *serial* index of the zone it
  spiked, since "the middle interior zone" differs between decompositions;
  `--compare` finds that zone, and lines up the answers, through each rank's
  `.gid` side-car.  The format is in `doc/partitioning.md`.  The tolerance is
  not zero: partitioning reorders the accumulation in `gradzatz`.
*/

#include "Ume/Comm_MPI.hh"
#include "Ume/Global_Ids.hh"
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
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <format>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

using Mesh = Ume::SOA_Idx::Mesh;
using DBLV_T = typename Ume::DS_Types::DBLV_T;
using DBLA_T = typename Ume::DS_Types::DBLA_T;
using VEC3V_T = typename Ume::DS_Types::VEC3V_T;
using VEC3A_T = typename Ume::DS_Types::VEC3A_T;
using VEC3_T = typename Ume::DS_Types::VEC3_T;

namespace {

//! The zone field the gradients are taken of
enum class Test_Field { SPIKE, QUADRATIC };

constexpr std::string_view field_name(Test_Field const f) {
  return f == Test_Field::SPIKE ? "spike" : "quadratic";
}

std::optional<Test_Field> parse_field(std::string_view const name) {
  if (name == "spike")
    return Test_Field::SPIKE;
  if (name == "quadratic")
    return Test_Field::QUADRATIC;
  return std::nullopt;
}

//! The `quadratic` field: x^2 + 2y^2 + 3z^2 + 5xy + 7yz + 11zx, by + and * only
double quadratic_field(VEC3_T const &r) {
  double const x = r[0], y = r[1], z = r[2];
  return x * x + 2.0 * y * y + 3.0 * z * z + 5.0 * x * y + 7.0 * y * z +
      11.0 * z * x;
}

struct Options {
  std::string basename;
  std::size_t iterations{1};
  //! Unset unless --field was given: --compare then takes the reference's
  std::optional<Test_Field> field;
  //! Write the zone gradients of this run out as a reference
  std::string dump_grad;
  //! Check the zone gradients of this run against a reference
  std::string compare;
  //! Allowed error, relative to the largest gradient in the reference
  double tol{1e-12};
};

//! One reference run's zone gradients, keyed by serial zone index
struct Reference {
  Test_Field field{Test_Field::SPIKE};
  //! -1 under `quadratic`, which spikes no zone
  int spike_gid{-1};
  std::map<int, VEC3_T> zgrad;
  //! The largest gradient magnitude anywhere in the reference
  double scale{0.0};
};

constexpr std::string_view synopsis{"Usage: ume_mpi [options] <basename>"};

void usage(std::ostream &os) {
  os << synopsis << R"(

Reads <basename>.NNNNN.ume on each rank and takes a zone-centered gradient.

Options:
  -i N               Repeat each timed kernel N times [1]
  --field F          The zone field to differentiate [spike]: spike (zero but
                     in one interior zone of each rank) or quadratic (a
                     second-degree polynomial of the zone's center, nonzero
                     everywhere)
  --dump-grad FILE   Write this run's zone gradients to FILE as a reference.
                     Only meaningful on one rank, where the partition is the
                     serial mesh; requires <basename>.NNNNN.gid.
  --compare FILE     Make the field FILE was made from, spiking the zone it
                     spiked, and check this run's zone gradients against it.
                     A --field that contradicts FILE is an error.  Requires
                     the .gid side-car.
  --tol F            Error allowed by --compare, relative to the largest
                     gradient in the reference [1e-12]
  -h, --help         This message
)";
}

//! What reading the command line turned out to mean
/*! Nothing here may std::exit(): MPI is already up, and MPI_Finalize() is
    reached only through comm.stop() in main. */
enum class Parse { RUN, HELP, ERROR };

//! Rank 0 says why the command line is wrong, and how to use ume_mpi
Parse usage_error(int const mype, auto const &...why) {
  if (mype == 0) {
    std::cerr << "ume_mpi: ";
    (std::cerr << ... << why);
    std::cerr << '\n'
              << synopsis << "\nTry \"ume_mpi --help\" for the options.\n";
  }
  return Parse::ERROR;
}

//! Says why, on anything but RUN
Parse parse_args(int argc, char *argv[], int mype, int numpe, Options &opt) {
  auto fail = [mype](auto const &...why) { return usage_error(mype, why...); };

  for (int i = 1; i < argc; ++i) {
    std::string_view const arg{argv[i]};
    //! The argument after this one, or nullptr when there is none
    auto next = [&]() -> char const * {
      return i + 1 < argc ? argv[++i] : nullptr;
    };

    if (arg == "-h" || arg == "--help") {
      if (mype == 0)
        usage(std::cout);
      return Parse::HELP;
    } else if (arg == "-i") {
      char const *const v = next();
      if (!v)
        return fail("-i needs an iteration count");
      /* from_chars into a size_t refuses a sign, so "-1" is an error rather
         than SIZE_MAX iterations, and the whole argument has to be the
         number. */
      if (!Ume::parse_number(v, opt.iterations))
        return fail("the iteration count after -i has to be a non-negative "
                    "integer, got \"",
            v, '"');
    } else if (arg == "--field") {
      char const *const v = next();
      if (!v)
        return fail("--field needs spike or quadratic");
      opt.field = parse_field(v);
      if (!opt.field)
        return fail(
            "the field after --field is spike or quadratic, got \"", v, '"');
    } else if (arg == "--dump-grad") {
      char const *const v = next();
      if (!v)
        return fail("--dump-grad needs a file name");
      opt.dump_grad = v;
    } else if (arg == "--compare") {
      char const *const v = next();
      if (!v)
        return fail("--compare needs a file name");
      opt.compare = v;
    } else if (arg == "--tol") {
      char const *const v = next();
      if (!v)
        return fail("--tol needs a tolerance");
      if (!Ume::parse_number(v, opt.tol))
        return fail(
            "the tolerance after --tol has to be a number, got \"", v, '"');
    } else if (arg.starts_with("-") && arg.size() > 1) {
      return fail("unknown option \"", arg, '"');
    } else if (opt.basename.empty()) {
      opt.basename = arg;
    } else {
      return fail("unexpected argument \"", arg, "\" after the basename \"",
          opt.basename, '"');
    }
  }

  if (opt.basename.empty())
    return fail("no mesh basename was given");
  if (!opt.dump_grad.empty() && !opt.compare.empty())
    return fail("--dump-grad and --compare are two different runs");
  if (!opt.dump_grad.empty() && numpe != 1)
    return fail("--dump-grad wants one rank, so that the partition it reads "
                "is the serial mesh; this run has ",
        numpe);
  return Parse::RUN;
}

bool read_mesh(std::string const &basename, int const mype, Mesh &mesh) {
  std::string const fname = Ume::mesh_filename(basename, mype);
  std::ifstream is(fname);
  if (!is) {
    std::cerr << "Unable to open file \"" << fname << "\" for reading."
              << std::endl;
    return false;
  }
  /* A file that is not a mesh can ask for more memory than there is. */
  try {
    mesh.read(is);
  } catch (std::exception const &e) {
    std::cerr << "Unable to read a mesh from file \"" << fname
              << "\": " << e.what() << std::endl;
    return false;
  }
  is.close();
  if (!is) {
    std::cerr << "Unable to read a mesh from file \"" << fname << "\"."
              << std::endl;
    return false;
  }
  return true;
}

//! What this rank's zones were called in the mesh the partition came from
bool read_zone_gids(std::string const &basename, int const mype,
    Mesh const &mesh, std::vector<int> &zgid) {
  std::string const fname = Ume::Part::rank_file(basename, mype, "gid");
  std::ifstream is(fname);
  if (!is) {
    std::cerr << "Unable to open file \"" << fname << "\" for reading.  Write "
              << "it with `ume_partition --global-ids`." << std::endl;
    return false;
  }
  try {
    Ume::Part::Global_Ids const g = Ume::Part::read_global_ids(is);
    Ume::Part::Kind_Ids const &zones = g[Ume::Part::ZONE];
    /* A side-car from another partitioning parses cleanly; check that it
       fits this mesh. */
    if (g.mype != mype || zones.local != mesh.zones.local_size() ||
        zones.gid.size() != static_cast<std::size_t>(mesh.zones.size())) {
      std::cerr << "\"" << fname << "\" does not describe this mesh."
                << std::endl;
      return false;
    }
    zgid = zones.gid;
  } catch (std::exception const &e) {
    std::cerr << "\"" << fname << "\": " << e.what() << std::endl;
    return false;
  }
  return true;
}

bool write_reference(std::string const &path, Mesh const &mesh,
    std::vector<int> const &zgid, Test_Field const field, int const spike,
    VEC3A_T const &zgrad) {
  std::ofstream os(path);
  if (!os) {
    std::cerr << "Unable to open file \"" << path << "\" for writing."
              << std::endl;
    return false;
  }

  std::vector<int> real;
  for (int z = 0; z < mesh.zones.local_size(); ++z)
    if (mesh.zones.mask[static_cast<std::size_t>(z)] >= 1)
      real.push_back(z);

  if (field == Test_Field::SPIKE) {
    os << "ume_grad 1\n";
    os << "spike " << zgid[static_cast<std::size_t>(spike)] << '\n';
  } else {
    os << "ume_grad 2\n";
    os << "field " << field_name(field) << '\n';
    os << "spike -1\n";
  }
  os << "zones " << real.size() << '\n';
  /* At least the 17 significant digits a double needs to round-trip through
     decimal, so the reference is exact. */
  os << std::scientific << std::setprecision(17);
  auto const h_zgrad = Ume::host_read(zgrad);
  for (int const z : real) {
    VEC3_T const &g = h_zgrad(z);
    os << zgid[static_cast<std::size_t>(z)] << ' ' << g[0] << ' ' << g[1] << ' '
       << g[2] << '\n';
  }
  return static_cast<bool>(os);
}

bool read_reference(std::string const &path, Reference &ref) {
  std::ifstream is(path);
  if (!is) {
    std::cerr << "Unable to open file \"" << path << "\" for reading."
              << std::endl;
    return false;
  }

  std::string tok;
  int version{}, nzones{};
  if (!(is >> tok >> version) || tok != "ume_grad" ||
      (version != 1 && version != 2)) {
    std::cerr << "\"" << path
              << "\" is not a version 1 or 2 gradient reference." << std::endl;
    return false;
  }
  if (version == 2) {
    std::string name;
    if (!(is >> tok >> name) || tok != "field") {
      std::cerr << "\"" << path << "\" has no field line after its version."
                << std::endl;
      return false;
    }
    std::optional<Test_Field> const field = parse_field(name);
    if (!field) {
      std::cerr << "\"" << path << "\" names an unknown field \"" << name
                << "\"." << std::endl;
      return false;
    }
    ref.field = *field;
  }
  if (!(is >> tok >> ref.spike_gid) || tok != "spike" ||
      !(is >> tok >> nzones) || tok != "zones") {
    std::cerr << "\"" << path << "\" has a malformed header." << std::endl;
    return false;
  }
  if (ref.field == Test_Field::QUADRATIC && ref.spike_gid != -1) {
    std::cerr << "\"" << path << "\" is a quadratic reference, which spikes "
              << "no zone, but its spike line names zone " << ref.spike_gid
              << "." << std::endl;
    return false;
  }

  for (int i = 0; i < nzones; ++i) {
    int gid{};
    VEC3_T g;
    if (!(is >> gid >> g[0] >> g[1] >> g[2])) {
      std::cerr << "\"" << path << "\" ends after " << i << " of " << nzones
                << " zones." << std::endl;
      return false;
    }
    ref.zgrad.emplace(gid, g);
    ref.scale = std::max(ref.scale, vectormag(g));
  }
  return true;
}

//! Check this rank's real zones against the reference; returns the mismatches
/*! Coverage of the serial mesh is `check_partitions`'s job, not this one's.
    A zone is a mismatch unless its error is known to be within the tolerance,
    so a NaN gradient is one, and so is every zone if `tol` is a NaN. */
int compare_reference(Reference const &ref, Mesh const &mesh,
    std::vector<int> const &zgid, VEC3A_T const &zgrad, double const tol,
    std::ostream &os) {
  double const allowed = tol * ref.scale;
  auto const h_zgrad = Ume::host_read(zgrad);
  int bad = 0, checked = 0;
  double worst = 0.0;

  for (int z = 0; z < mesh.zones.local_size(); ++z) {
    if (mesh.zones.mask[static_cast<std::size_t>(z)] < 1)
      continue;
    int const gid = zgid[static_cast<std::size_t>(z)];
    auto const it = ref.zgrad.find(gid);
    if (it == ref.zgrad.end()) {
      os << "PE" << mesh.mype << " zone " << z << " (global " << gid
         << ") is not in the reference\n";
      bad += 1;
      continue;
    }
    checked += 1;
    double const err = vectormag(h_zgrad(z) - it->second);
    /* Both tests are written so that a NaN fails and sticks: std::max would
       drop it, and `err > allowed` is false for it. */
    if (std::isnan(err) || err > worst)
      worst = err;
    if (!(err <= allowed)) {
      os << "PE" << mesh.mype << " zone " << z << " (global " << gid
         << "): " << h_zgrad(z) << " vs. " << it->second << ", off by " << err
         << '\n';
      bad += 1;
    }
  }

  os << "PE" << mesh.mype << ": " << checked << " zones compared, worst error "
     << worst << " of " << allowed << " allowed" << std::endl;
  return bad;
}

// Unused: its call in main is commented out.
[[maybe_unused]] bool test_point_gathscat(Mesh &mesh);
void report_stencil_diffs(Mesh const &mesh, int const &centered_zone_index,
    VEC3A_T const &zgrad, VEC3A_T const &pgrad);
bool checksums_requested();
template <class Field>
void print_checksum(int const mype, char const *const name, Field const &field);

} // namespace

/*! The body of ume_mpi.
    This is kept separate from main() so that the Mesh is destroyed before
    Ume::finalize() runs: a Mesh owns Kokkos views, which must be released
    while Kokkos is still initialized. */
static int run(int argc, char *argv[], Ume::Comm::MPI &comm) {
  /* The early returns below are safe only because they fail alike on every
     rank. */
  Options opt;
  switch (parse_args(argc, argv, comm.pe(), comm.numpe(), opt)) {
  case Parse::RUN:
    break;
  case Parse::HELP:
    return EXIT_SUCCESS;
  case Parse::ERROR:
    return EXIT_FAILURE;
  }
  size_t const ic = opt.iterations;
  bool const referencing = !opt.dump_grad.empty() || !opt.compare.empty();

  Reference ref;
  if (!opt.compare.empty() && !read_reference(opt.compare, ref)) {
    /* Every rank reads the reference, and one that cannot must not leave the
       others waiting in the gathscat. */
    comm.abort("this rank could not read the reference gradients");
    return EXIT_FAILURE; // not reached; abort() is not declared [[noreturn]]
  }
  Test_Field field = opt.field.value_or(Test_Field::SPIKE);
  if (!opt.compare.empty()) {
    if (opt.field && *opt.field != ref.field) {
      usage_error(comm.pe(), "--field ", field_name(*opt.field),
          " contradicts \"", opt.compare, "\", which is a ",
          field_name(ref.field), " reference");
      return EXIT_FAILURE;
    }
    field = ref.field;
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
  if (!read_mesh(opt.basename, comm.pe(), mesh)) {
    comm.abort("this rank could not read its mesh file");
    return EXIT_FAILURE; // not reached; abort() is not declared [[noreturn]]
  }

  std::vector<int> zgid;
  if (referencing && !read_zone_gids(opt.basename, comm.pe(), mesh, zgid)) {
    /* Abort, as for the mesh file above: one rank can lack its side-car while
       the others wait in the gathscat. */
    comm.abort("this rank could not read its .gid side-car");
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
   * property of the mesh generator, not something a driver can assume.
   * `gen_brick` appends every boundary zone after every real one, so on a
   * rank where boundary zones are at least half of the local zones the upper
   * half of the range is entirely mask == -1 and the scan runs off the end --
   * leaving czi == local_size(), which asserts in a Debug build and in a
   * Release build spikes a ghost zone, or writes past `zfield` entirely on a
   * rank that has no ghosts. */
  auto const &kztyp = mesh.zones.mask;
  int const zl = mesh.zones.local_size();
  auto const is_interior = [](short const mask) { return mask >= 1; };
  auto const num_interior =
      std::ranges::count_if(kztyp.begin(), kztyp.begin() + zl, is_interior);
  if (field == Test_Field::SPIKE && opt.compare.empty() && num_interior == 0) {
    /* One rank returning while the others wait in a gathscat would hang the
       job, so this has to take the whole job down. */
    comm.abort("this rank holds no interior zones, and a spike run without "
               "--compare seeds one on every rank (--field quadratic seeds "
               "none)");
    return EXIT_FAILURE; // not reached; abort() is not declared [[noreturn]]
  }

  /* A check of the results that fails sets this, but the run still goes to
     the end: the other ranks are still to exchange with this one. */
  int status = EXIT_SUCCESS;

  /* Under --compare, only the rank holding the reference's zone spikes it;
     czi stays -1 everywhere else. */
  int czi = -1;
  if (field == Test_Field::SPIKE && !opt.compare.empty()) {
    for (int z = 0; z < zl; ++z)
      if (zgid[static_cast<std::size_t>(z)] == ref.spike_gid &&
          is_interior(kztyp[z])) {
        czi = z;
        break;
      }
    if (czi >= 0)
      std::cout << "PE" << comm.pe() << " holds the reference's zone "
                << ref.spike_gid << " at index " << czi << std::endl;
    /* If no rank holds it, nothing is spiked, and the comparison could pass
       on a field that is zero everywhere, or on no zones at all. */
    if (!comm.any_rank(czi >= 0)) {
      if (comm.pe() == 0)
        std::cerr << "ume_mpi: no rank holds the reference's zone "
                  << ref.spike_gid << " as an interior zone" << std::endl;
      status = EXIT_FAILURE;
    }
  } else if (field == Test_Field::SPIKE) {
    /* The middle interior zone, located by counting rather than by building
       the list of them: on a production rank that list would be millions of
       ints, held only to read one of them. */
    for (int z = 0, seen = 0; z < zl; ++z) {
      if (is_interior(kztyp[z]) && seen++ == num_interior / 2) {
        czi = z;
        break;
      }
    }
    assert(czi >= 0);
  }

  /* The spike is zero but in zone czi; quadratic sets every zone.  A ghost
   * of the spiked zone is left at zero: `gradzatz` reads the field only
   * through corners with `mask >= 1`, and a ghost zone has none. */
  DBLA_T zfield("zfield", mesh.zones.size());
  if (czi >= 0)
    Ume::host_write(zfield)(czi) = 100000.0;
  if (field == Test_Field::QUADRATIC) {
    auto const &zcoord = mesh.ds->caccess_vec3v("zcoord");
    auto const h_zfield = Ume::host_overwrite(zfield);
    for (std::size_t z = 0; z < h_zfield.extent(0); ++z)
      h_zfield(z) = quadratic_field(zcoord[z]);
  }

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

  /* The two kernels have to agree. */
  constexpr double tol = 1e-6;
  if (Ume::report_gradient_mismatches(
          mesh, zgrad, zgrad_invert, pgrad, pgrad_invert, tol, std::cout) > 0)
    status = EXIT_FAILURE;

  /* Double check that the gradients are non-zero where we expect, around the
     spiked zone, so only on the rank that holds it. */
  if (czi >= 0)
    report_stencil_diffs(mesh, czi, zgrad, pgrad);

  if (!opt.dump_grad.empty()) {
    if (write_reference(opt.dump_grad, mesh, zgid, field, czi, zgrad))
      std::cout << "Wrote the reference gradients to \"" << opt.dump_grad
                << "\"" << std::endl;
    else
      status = EXIT_FAILURE;
  } else if (!opt.compare.empty()) {
    /* Every rank returns its own verdict, and none leaves early: a rank
       that did would leave the others waiting in a collective. */
    if (compare_reference(ref, mesh, zgid, zgrad, opt.tol, std::cout) > 0)
      status = EXIT_FAILURE;
  }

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

  /* Every rank leaves with the same status, and none leaves before all have
     flushed their reports: a launcher may end the job at the first nonzero
     exit. */
  std::cout.flush();
  if (comm.any_rank(status != EXIT_SUCCESS)) {
    status = EXIT_FAILURE;
    if (comm.pe() == 0)
      std::cerr << "ume_mpi: a result check failed on at least one rank"
                << std::endl;
  }

  return status;
}

int main(int argc, char *argv[]) {
  /* Initialize MPI and instantiate the MPI Transport. */
  Ume::Comm::MPI comm(&argc, &argv);

  /* Initialize Kokkos and the memory pool. This should happen right
   * after the call to MPI_Init for best performance, and before parse_args:
   * it strips the --kokkos-* arguments, which parse_args would reject. */
  Ume::initialize(argc, argv);

  /* Leave main only through teardown() or comm.abort(): mpiexec reports a
     rank that skips MPI_Finalize() as having died, even on --help. */
  auto teardown = [&comm](int status) {
    Ume::finalize();
    comm.stop();
    return status;
  };

  return teardown(run(argc, argv, comm));
}

namespace {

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

/* Report the zones and points with a nonzero gradient that are outside the
   stencil of the seeded zone.  These do not fail the run: on a decomposed mesh
   the other ranks' seeds reach this rank's gradients too, so the lines appear
   where the kernels are right. */
void report_stencil_diffs(Mesh const &mesh, int const &centered_zone_index,
    VEC3A_T const &zgrad, VEC3A_T const &pgrad) {
  auto const &kztyp = mesh.zones.mask;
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
