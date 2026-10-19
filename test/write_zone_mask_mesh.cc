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
  \file write_zone_mask_mesh.cc

  Writes a single-rank Ume binary mesh that has local zones with the masks
  given on the command line and, unless --interior-points asks for points, no
  other entities:

      write_zone_mask_mesh [--interior-points=<count>] [--drop-last=<bytes>]
          <output.ume> [<zone mask>...]

  With no masks the mesh is empty, as a rank of an over-decomposed mesh is.
  The ume_mpi tests use these to place the interior zones (mask >= 1) where the
  driver's choice of a zone to seed its gradient has to find them.

  --interior-points adds that many local points with mask 1 (interior) and no
  corners, so nothing contributes to their control volume: a gradient divides
  zero by zero there, and the ume_mpi test of a NaN gradient reads it.  Without
  it the mesh has no points.

  --drop-last cuts that many bytes off the end of the file once it is written,
  for the tests of a truncated mesh file.
*/

#include "Ume/SOA_Idx_Mesh.hh"
#include "Ume/process_mgmt.hh"
#include <charconv>
#include <concepts>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>
#include <span>
#include <string_view>
#include <system_error>
#include <vector>

namespace {

/* The zone mask in `text`, or nothing if it is not entirely a `short`. */
std::optional<short> parse_mask(std::string_view const text) {
  short value{};
  auto const [end, ec] =
      std::from_chars(text.data(), text.data() + text.size(), value);
  if (ec != std::errc{} || end != text.data() + text.size())
    return std::nullopt;
  return value;
}

/* The count in `text`, or nothing if it is not entirely a `Count`. */
template <std::integral Count>
std::optional<Count> parse_count(std::string_view const text) {
  Count value{};
  auto const [end, ec] =
      std::from_chars(text.data(), text.data() + text.size(), value);
  if (ec != std::errc{} || end != text.data() + text.size())
    return std::nullopt;
  return value;
}

} // namespace

namespace {
int write_mask_mesh(char const *fname, std::vector<short> const &masks,
    int interior_points, std::uintmax_t drop_last);
} // namespace

int main(int argc, char *argv[]) {
  std::span<char *const> args(argv, static_cast<std::size_t>(argc));
  std::uintmax_t drop_last{0};
  int interior_points{0};
  constexpr std::string_view drop_last_flag{"--drop-last="};
  constexpr std::string_view interior_points_flag{"--interior-points="};
  while (args.size() >= 2 && std::string_view{args[1]}.starts_with("--")) {
    std::string_view const arg{args[1]};
    if (arg.starts_with(drop_last_flag)) {
      std::string_view const text = arg.substr(drop_last_flag.size());
      auto const count = parse_count<std::uintmax_t>(text);
      if (!count) {
        std::cerr << "write_zone_mask_mesh: \"" << text
                  << "\" is not a byte count\n";
        return EXIT_FAILURE;
      }
      drop_last = *count;
    } else if (arg.starts_with(interior_points_flag)) {
      std::string_view const text = arg.substr(interior_points_flag.size());
      auto const count = parse_count<int>(text);
      if (!count || *count < 0) {
        std::cerr << "write_zone_mask_mesh: \"" << text
                  << "\" is not a point count\n";
        return EXIT_FAILURE;
      }
      interior_points = *count;
    } else {
      std::cerr << "write_zone_mask_mesh: unknown option \"" << arg << "\"\n";
      return EXIT_FAILURE;
    }
    args = args.subspan(1);
  }
  if (args.size() < 2) {
    std::cerr << "Usage: write_zone_mask_mesh [--interior-points=<count>] "
                 "[--drop-last=<bytes>] <output.ume> [<zone mask>...]\n";
    return EXIT_FAILURE;
  }

  std::vector<short> masks;
  for (std::string_view const text : args.subspan(2)) {
    auto const mask = parse_mask(text);
    if (!mask) {
      std::cerr << "write_zone_mask_mesh: \"" << text
                << "\" is not a zone mask\n";
      return EXIT_FAILURE;
    }
    masks.push_back(*mask);
  }

  /* A Mesh owns Kokkos views, so Kokkos has to be up before one is created
     and still up when it is destroyed. */
  Ume::initialize(argc, argv);
  int const status =
      write_mask_mesh(args[1], masks, interior_points, drop_last);
  Ume::finalize();
  return status;
}

namespace {

int write_mask_mesh(char const *const fname, std::vector<short> const &masks,
    int const interior_points, std::uintmax_t const drop_last) {
  Ume::SOA_Idx::Mesh mesh;
  mesh.ivtag = UME_VERSION_2;
  mesh.mype = 0;
  mesh.numpe = 1;
  mesh.geo = Ume::SOA_Idx::Mesh::CARTESIAN;
  mesh.dump_iotas = false;
  Ume::SOA_Idx::Entity *const empty[] = {
      &mesh.edges, &mesh.faces, &mesh.sides, &mesh.corners, &mesh.iotas};
  for (Ume::SOA_Idx::Entity *const e : empty)
    e->resize(0, 0, 0);
  mesh.points.resize(interior_points, interior_points, 0);
  mesh.points.mask.assign(static_cast<std::size_t>(interior_points), 1);
  int const nzones = static_cast<int>(masks.size());
  mesh.zones.resize(nzones, nzones, 0);
  mesh.zones.mask = masks;

  std::ofstream os(fname, std::ios::binary);
  if (!os) {
    std::cerr << "write_zone_mask_mesh: cannot open \"" << fname
              << "\" for writing\n";
    return EXIT_FAILURE;
  }
  mesh.write(os);
  os.close();
  if (!os) {
    std::cerr << "write_zone_mask_mesh: failed writing \"" << fname << "\"\n";
    return EXIT_FAILURE;
  }
  if (drop_last > 0) {
    std::filesystem::path const path{fname};
    std::uintmax_t const size = std::filesystem::file_size(path);
    if (drop_last > size) {
      std::cerr << "write_zone_mask_mesh: cannot drop " << drop_last
                << " bytes from the " << size << " of \"" << fname << "\"\n";
      return EXIT_FAILURE;
    }
    std::filesystem::resize_file(path, size - drop_last);
  }
  return EXIT_SUCCESS;
}

} // namespace
