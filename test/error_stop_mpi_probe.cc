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
  \file error_stop_mpi_probe.cc

  Initializes MPI and calls Ume::error_stop, with an MPI_Abort that returns:

      error_stop_mpi_probe

  The MPI standard asks MPI_Abort only for a best attempt at aborting, so it
  may return, and it may return MPI_SUCCESS.  This file defines MPI_Abort
  itself: it prints a marker line, showing that halt() took its MPI branch,
  and returns MPI_SUCCESS without aborting.  error_stop must still not return;
  if it does, the probe says so, finalizes MPI and exits 0.

  The definition here replaces libmpi's only because libUme is a static
  archive: the linker binds the archive's reference to MPI_Abort to the
  definition in this object file.  A shared libUme would bind to libmpi's
  MPI_Abort instead (on macOS, by its two-level namespace), and the probe
  would test nothing, so test/CMakeLists.txt builds it only for a static Ume.
*/

#include "Ume/process_mgmt.hh"
#include <cstdio>
#include <cstdlib>
#include <mpi.h>

int MPI_Abort(MPI_Comm, int) {
  std::printf("error_stop_mpi_probe: MPI_Abort called; it returns\n");
  std::fflush(stdout);
  return MPI_SUCCESS;
}

int main(int argc, char *argv[]) {
  MPI_Init(&argc, &argv);
  Ume::error_stop("error_stop_mpi_probe: stopping.");
  std::printf("error_stop_mpi_probe: error_stop returned\n");
  MPI_Finalize();
  return EXIT_SUCCESS;
}
