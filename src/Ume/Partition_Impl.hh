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
  \file Ume/Partition_Impl.hh

  The seam between `Partition.hh` and the files that implement the methods.

  The methods live in one translation unit per family, so that a family
  backed by an external library compiles out whole with it; this header is how
  `make()` reaches their otherwise file-local classes.  Adding a family is a
  `make_*` declaration here, its definition in the new file, and a line in
  `make()`.  A method overrides `Partitioner::do_assign()`, not `assign()`.

  Not installed: nothing outside `libume` should construct a `Partitioner`
  except through `make()`.
*/

#ifndef UME_PARTITION_IMPL_HH
#define UME_PARTITION_IMPL_HH 1

#include "Ume/Partition.hh"
#include "Ume/SOA_Idx_Mesh.hh"
#include <memory>
#include <vector>

namespace Ume {
namespace Part {

/*! @name The method factories, one per implementation file

    `m` is the table entry `find_method()` matched, already checked for
    availability; the geometric and grid methods take their `name()` and
    `describe()` straight from it, so one class serves several table entries.
    A factory handed a name it does not implement returns nullptr. */
///@{

//! `slab`, `slab-x/y/z`, `block`, `pencil`, `rcb`, `rib`, `morton`, `hilbert`
std::unique_ptr<Partitioner> make_geometric(Method const &m);

//! `bfs`, `bfs-kl`
std::unique_ptr<Partitioner> make_bfs(Method const &m);

//! `metis-kway-cut`, `metis-kway-vol`, `metis-rb`; nothing without METIS
std::unique_ptr<Partitioner> make_metis(Method const &m);

//! `kahypar`, `kahypar-quality`, `kahypar-det`; nothing without Mt-KaHyPar
std::unique_ptr<Partitioner> make_kahypar(Method const &m);

///@}

} // namespace Part
} // namespace Ume

#endif
