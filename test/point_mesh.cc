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
  \file point_mesh.cc

  Writes, or prints the point coordinates of, a single-rank Ume binary mesh:

      point_mesh write <output.ume> [<x>[,<y>,<z>]...]
      point_mesh print <input.ume>
      point_mesh move <input.ume> <output.ume> <point> <x>[,<y>,<z>]

  `write` makes a mesh whose only entities are local points, one per argument,
  at (x, y, z), or at (x, 0, 0) where only <x> is given.  `print` writes one
  line per point of any mesh, "point <i>: x y z", with each coordinate in its
  shortest round-trip form.  The scale_mesh tests write a mesh with the first,
  run scale_mesh on it, and read where the stitched copy of each point landed
  with the second.

  `move` copies any mesh with point <point> put at (x, y, z) and nothing else
  changed.  A coordinate may be `nan` or `inf`: the ume_mpi --compare test
  moves a point to NaN to make a kernel compute a gradient that is not a
  number.
*/

#include "Ume/SOA_Idx_Mesh.hh"
#include "Ume/process_mgmt.hh"
#include <array>
#include <charconv>
#include <cstdlib>
#include <format>
#include <fstream>
#include <iostream>
#include <optional>
#include <ranges>
#include <span>
#include <string_view>
#include <system_error>
#include <vector>

namespace {

/* The number in `text`, or nothing if it is not entirely a `double`. */
std::optional<double> parse_coord(std::string_view const text) {
  double value{};
  auto const [end, ec] =
      std::from_chars(text.data(), text.data() + text.size(), value);
  if (ec != std::errc{} || end != text.data() + text.size())
    return std::nullopt;
  return value;
}

/* The point in `text`, "x" or "x,y,z", or nothing if it is neither. */
std::optional<std::array<double, 3>> parse_point(std::string_view const text) {
  std::array<double, 3> point{};
  std::size_t n{0};
  for (auto const part : std::views::split(text, ',')) {
    auto const coord = parse_coord(std::string_view{part.begin(), part.end()});
    if (n == point.size() || !coord)
      return std::nullopt;
    point[n++] = *coord;
  }
  if (n != 1 && n != point.size())
    return std::nullopt;
  return point;
}

int write_mesh(char const *const fname, std::span<char *const> const args) {
  std::vector<std::array<double, 3>> coords;
  for (std::string_view const text : args) {
    auto const point = parse_point(text);
    if (!point) {
      std::cerr << "point_mesh: \"" << text << "\" is not a point\n";
      return EXIT_FAILURE;
    }
    coords.push_back(*point);
  }

  Ume::SOA_Idx::Mesh mesh;
  mesh.ivtag = UME_VERSION_2;
  mesh.mype = 0;
  mesh.numpe = 1;
  mesh.geo = Ume::SOA_Idx::Mesh::CARTESIAN;
  mesh.dump_iotas = false;
  Ume::SOA_Idx::Entity *const empty[] = {&mesh.zones, &mesh.edges, &mesh.faces,
      &mesh.sides, &mesh.corners, &mesh.iotas};
  for (Ume::SOA_Idx::Entity *const e : empty)
    e->resize(0, 0, 0);
  int const npoints = static_cast<int>(coords.size());
  mesh.points.resize(npoints, npoints, 0);
  auto &pcoord = mesh.ds->access_vec3v("pcoord");
  for (int p = 0; p < npoints; ++p)
    pcoord[p] = Ume::SOA_Idx::PtCoord{std::array<double, 3>{coords[p]}};

  std::ofstream os(fname, std::ios::binary);
  if (!os) {
    std::cerr << "point_mesh: cannot open \"" << fname << "\" for writing\n";
    return EXIT_FAILURE;
  }
  mesh.write(os);
  os.close();
  if (!os) {
    std::cerr << "point_mesh: failed writing \"" << fname << "\"\n";
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}

int print_mesh(char const *const fname) {
  std::ifstream is(fname, std::ios::binary);
  if (!is) {
    std::cerr << "point_mesh: cannot open \"" << fname << "\" for reading\n";
    return EXIT_FAILURE;
  }
  Ume::SOA_Idx::Mesh mesh;
  mesh.read(is);
  if (!is) {
    std::cerr << "point_mesh: failed reading \"" << fname << "\"\n";
    return EXIT_FAILURE;
  }
  auto const &pcoord = mesh.ds->caccess_vec3v("pcoord");
  for (int p = 0; p < mesh.points.size(); ++p)
    std::cout << std::format(
        "point {}: {} {} {}\n", p, pcoord[p][0], pcoord[p][1], pcoord[p][2]);
  return EXIT_SUCCESS;
}

int move_point(char const *const in_name, char const *const out_name,
    std::string_view const index_text, std::string_view const point_text) {
  int index{};
  auto const [end, ec] = std::from_chars(
      index_text.data(), index_text.data() + index_text.size(), index);
  if (ec != std::errc{} || end != index_text.data() + index_text.size()) {
    std::cerr << "point_mesh: \"" << index_text << "\" is not a point index\n";
    return EXIT_FAILURE;
  }
  auto const point = parse_point(point_text);
  if (!point) {
    std::cerr << "point_mesh: \"" << point_text << "\" is not a point\n";
    return EXIT_FAILURE;
  }

  std::ifstream is(in_name, std::ios::binary);
  if (!is) {
    std::cerr << "point_mesh: cannot open \"" << in_name << "\" for reading\n";
    return EXIT_FAILURE;
  }
  Ume::SOA_Idx::Mesh mesh;
  mesh.read(is);
  if (!is) {
    std::cerr << "point_mesh: failed reading \"" << in_name << "\"\n";
    return EXIT_FAILURE;
  }
  if (index < 0 || index >= mesh.points.size()) {
    std::cerr << "point_mesh: \"" << in_name << "\" has no point " << index
              << "; it has " << mesh.points.size() << '\n';
    return EXIT_FAILURE;
  }
  mesh.ds->access_vec3v("pcoord")[static_cast<std::size_t>(index)] =
      Ume::SOA_Idx::PtCoord{std::array<double, 3>{*point}};

  std::ofstream os(out_name, std::ios::binary);
  if (!os) {
    std::cerr << "point_mesh: cannot open \"" << out_name << "\" for writing\n";
    return EXIT_FAILURE;
  }
  mesh.write(os);
  os.close();
  if (!os) {
    std::cerr << "point_mesh: failed writing \"" << out_name << "\"\n";
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}

} // namespace

int main(int argc, char *argv[]) {
  std::span<char *const> const args(argv, static_cast<std::size_t>(argc));
  std::string_view const command{args.size() >= 3 ? args[1] : ""};
  bool const known = command == "write" ||
      (command == "print" && args.size() == 3) ||
      (command == "move" && args.size() == 6);
  if (!known) {
    std::cerr << "Usage: point_mesh write <output.ume> [<x>[,<y>,<z>]...]\n"
                 "       point_mesh print <input.ume>\n"
                 "       point_mesh move <input.ume> <output.ume> <point> "
                 "<x>[,<y>,<z>]\n";
    return EXIT_FAILURE;
  }

  /* A Mesh owns Kokkos views, so Kokkos has to be up before one is created
     and still up when it is destroyed. */
  Ume::initialize(argc, argv);
  int status{};
  if (command == "write")
    status = write_mesh(args[2], args.subspan(3));
  else if (command == "print")
    status = print_mesh(args[2]);
  else
    status = move_point(args[2], args[3], args[4], args[5]);
  Ume::finalize();
  return status;
}
