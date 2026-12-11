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
\file Ume/Comm_MPI.cc
*/

#ifdef HAVE_MPI

#include "Ume/Comm_MPI.hh"
#include <cassert>
#include <iostream>
#include <mpi.h>
#include <vector>

namespace Ume {
namespace Comm {

MPI::MPI(int *argc, char ***argv) : use_virtual_ranks_{false}, v2r_rank_{} {
  MPI_Init(argc, argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank_);
  MPI_Comm_size(MPI_COMM_WORLD, &numpe_);
  /*
      This is what we should probably be doing, but it wasn't returning the same
      result on all PEs.

      int flag;
      MPI_Comm_get_attr(MPI_COMM_WORLD, MPI_TAG_UB, &max_tag_, &flag);
  */
  max_tag_ = 32000;
}

void MPI::set_virtual_rank(int const virtual_rank) {
  use_virtual_ranks_ = true;
  std::vector<int> r2v(numpe_, -1);
  r2v[rank_] = virtual_rank;
  MPI_Allgather(
      MPI_IN_PLACE, 1, MPI_INT, r2v.data(), 1, MPI_INT, MPI_COMM_WORLD);
  for (int i = 0; i < numpe_; ++i) {
    v2r_rank_.insert(std::make_pair(r2v[i], i));
  }
}

int MPI::get_tag() {
  static int curr_tag = 1;
  if (curr_tag >= max_tag_) {
    curr_tag = 1;
  }
  return curr_tag++;
}

template <class T> struct MPI_Datatype_Map {};
template <> struct MPI_Datatype_Map<int> {
  static MPI_Datatype mpi_type() { return MPI_INT; }
};

template <> struct MPI_Datatype_Map<double> {
  static MPI_Datatype mpi_type() { return MPI_DOUBLE; }
};

template <class T>
int exchange_impl(MPI &comm_mpi, Buffers<T> const &sends, Buffers<T> &recvs) {
  using base_type = typename Buffers<T>::base_type;
  MPI_Datatype const msgtype = MPI_Datatype_Map<base_type>::mpi_type();
  int const tag = comm_mpi.get_tag();

  size_t const nrecvs = recvs.remotes.size();
  size_t const nsends = sends.remotes.size();
  std::vector<MPI_Request> reqs(nrecvs + nsends);

  /* An empty remote can have buf_offset == buf.size(), so the start addresses
     are offsets from data() rather than &buf[buf_offset], which would index
     one past the end. */
  /* Post the non-blocking receives */
  for (size_t i = 0; i < nrecvs; ++i) {
    base_type *start = recvs.buf.data() + recvs.remotes[i].buf_offset;
    int const rmtpe = comm_mpi.translate_pe(recvs.remotes[i].pe);
    int stat = MPI_Irecv(start, recvs.remotes[i].buf_len, msgtype, rmtpe, tag,
        MPI_COMM_WORLD, &(reqs[i]));
    assert(stat == MPI_SUCCESS);
  }

  /* Post non-blocking sends */
  for (size_t i = 0; i < nsends; ++i) {
    base_type const *start = sends.buf.data() + sends.remotes[i].buf_offset;
    int const rmtpe = comm_mpi.translate_pe(sends.remotes[i].pe);
    int stat = MPI_Isend(start, sends.remotes[i].buf_len, msgtype, rmtpe, tag,
        MPI_COMM_WORLD, &(reqs[i + nrecvs]));
    assert(stat == MPI_SUCCESS);
  }

  /* Wait for MPI to work through all of that */
  std::vector<MPI_Status> stats(nrecvs + nsends);
  MPI_Waitall(static_cast<int>(nrecvs + nsends), reqs.data(), stats.data());

  return 0;
}

void MPI::exchange(
    Buffers<DS_Types::INTV_T> const &sends, Buffers<DS_Types::INTV_T> &recvs) {
  exchange_impl(*this, sends, recvs);
}
void MPI::exchange(
    Buffers<DS_Types::DBLV_T> const &sends, Buffers<DS_Types::DBLV_T> &recvs) {
  exchange_impl(*this, sends, recvs);
}
void MPI::exchange(
    Buffers<DS_Types::DBLA_T> const &sends, Buffers<DS_Types::DBLA_T> &recvs) {
  /* The buffers are host std::vectors of base_type whatever the field type is,
     so this needs no special handling for a view-backed field. */
  exchange_impl(*this, sends, recvs);
}
void MPI::exchange(Buffers<DS_Types::VEC3V_T> const &sends,
    Buffers<DS_Types::VEC3V_T> &recvs) {
  exchange_impl(*this, sends, recvs);
}
void MPI::exchange(Buffers<DS_Types::VEC3A_T> const &sends,
    Buffers<DS_Types::VEC3A_T> &recvs) {
  /* As for DBLA_T: the buffers are host std::vectors of base_type. */
  exchange_impl(*this, sends, recvs);
}

bool MPI::any_rank(bool const local) const {
  int const mine = local ? 1 : 0;
  int any = mine;
  MPI_Allreduce(&mine, &any, 1, MPI_INT, MPI_LOR, MPI_COMM_WORLD);
  return any != 0;
}

int MPI::stop() {
  MPI_Finalize();
  return 0;
}

void MPI::abort(char const *const message) {
  std::cerr << "Transport::abort: " << message << std::endl;
  MPI_Abort(MPI_COMM_WORLD, 1);
}

} // namespace Comm
} // namespace Ume

#endif
