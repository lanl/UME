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
\file Ume/process_mgmt.cc
*/

#include "process_mgmt.hh"
#include "memory.hh"

#include <charconv>
#include <cstdio>
#include <cstdlib>
#include <cxxabi.h>
#ifdef HAVE_MPI
#include <mpi.h>
#endif
/* libunwind is host-only, so it stays out of the device passes as well as
   the CUDA builds: HIP compiles this file for the GPU too. On an MI300A, with
   Kokkos' OpenMP backend adding -fopenmp, that pass stopped on an undeclared
   unw_strerror -- most likely because it found LLVM's own libunwind.h, which
   lacks unw_strerror before LLVM 22, instead of the system one. */
#if !defined(__CUDACC__) && !defined(__HIP_DEVICE_COMPILE__)
#ifndef NO_LIBUNWIND
#define UNW_LOCAL_ONLY
#include <libunwind.h>
#endif
#endif

static bool ume_is_initialized = false;
static bool ume_is_finalized = false;

namespace {

void show_backtrace() {
#if !defined(__CUDACC__) && !defined(__HIP_DEVICE_COMPILE__)
#ifdef NO_LIBUNWIND
  std::printf("No libunwind backtrace available on this platform.\n");
#else
  /* Limit on the number of stack frames output.
   * Set to a large number to disable. */
  constexpr int max_stack_frames = 0xFFFF;
  constexpr int namelen = 0xFFF;

  unw_context_t uc;
  if (unw_getcontext(&uc)) {
    std::printf("<stack trace unavailable>\n");
    return;
  }

  unw_cursor_t cursor;
  if (unw_init_local(&cursor, &uc)) {
    std::printf("<stack trace unavailable>\n");
    return;
  }

  unw_word_t ip, sp, offset;
  int stack_frame_count = 0, name_status, step_status;
  char procname[namelen];
  do {
    if (stack_frame_count < max_stack_frames) {
      name_status = unw_get_proc_name(&cursor, procname, namelen, &offset);
      if (name_status) {
        std::printf("%2d: <no information>\n", stack_frame_count);
      } else {
        if (unw_get_reg(&cursor, UNW_REG_IP, &ip))
          ip = 0xDEADBEEF;
        if (unw_get_reg(&cursor, UNW_REG_SP, &sp))
          sp = 0xDEADBEEF;
        /* Demangle the C++ symbol name when we can; __cxa_demangle returns
           null and a non-zero status for anything it cannot parse (a C symbol,
           for instance), in which case fall back to the raw name. */
        int status = 0;
        char *demangled = abi::__cxa_demangle(procname, nullptr, nullptr,
            &status);
        std::printf("%2d: ip = %#010lx, sp = %#014lx: %s\n", stack_frame_count,
            static_cast<unsigned long>(ip), static_cast<unsigned long>(sp),
            status == 0 ? demangled : procname);
        std::free(demangled);
      }
    }
    stack_frame_count += 1;
  } while ((step_status = unw_step(&cursor)) > 0);
  if (step_status < 0) {
    std::printf("<stack trace truncated by libunwind error>\n\t%s\n",
        unw_strerror(step_status));
  } else if (stack_frame_count >= max_stack_frames) {
    std::printf("<stack trace output truncated at %d/%d frames>\n",
        max_stack_frames, stack_frame_count);
  }
#endif
#endif
}

/* Flush, so that the message survives the exit that follows: halt() leaves
 * through MPI_Abort or std::_Exit, and neither need flush stdio buffers, while
 * stdout is fully buffered when redirected to a file or pipe. */
void report_error(char const msg[], bool const show_bt) {
  std::printf("\n%s\n", msg);
  if (show_bt)
    show_backtrace();
  std::fflush(stdout);
}

/* Every exit is std::_Exit, not std::exit: the error path runs no static
 * destructors or atexit handlers, so the memory pool's Finalize (called by the
 * destructor of the function-local static behind GetMemPool()) and its
 * assertion that no claims are outstanding never run, and nothing is freed
 * under a Kokkos that may already be gone.  report_error has flushed stdout;
 * stderr is unbuffered.  The standard asks MPI_Abort only for a best attempt,
 * so it may return, with any status, MPI_SUCCESS included; its status is
 * ignored, and every path ends in std::_Exit. */
[[noreturn]] void halt() {
#ifdef HAVE_MPI
  int mpi_is_initialized, mpi_is_finalized;
  MPI_Initialized(&mpi_is_initialized);
  MPI_Finalized(&mpi_is_finalized);

  if (mpi_is_initialized && !mpi_is_finalized)
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#endif
  std::_Exit(EXIT_FAILURE);
}

std::optional<size_t> get_env_size(char const name[]) {
  if (char const *const s = std::getenv(name)) {
    size_t value{};
    std::string_view sv{s};

    auto [ptr, e] = std::from_chars(sv.data(), sv.data() + sv.size(), value);
    if (e == std::errc{} && ptr == sv.data() + sv.size()) {
      return value;
    }
  }
  return std::nullopt;
}

} // namespace

namespace Ume {

/* First initialize Kokkos, then the memory pool */
void initialize(int &argc, char *argv[]) {
  Kokkos::initialize(argc, argv);

  /* Several drivers report a bad input by calling exit() from deep inside a
     parser, which skips the finalize() at the end of main.  Kokkos then tears
     its backend down during static destruction, which the CUDA backend reports
     as a cudaErrorCudartUnloading abort -- turning a clean "bad input" exit
     into a crash.  exit() runs atexit handlers and static destructors in the
     reverse order of registration and construction, so registering finalize()
     after Kokkos::initialize and the first GetMemPool() have constructed their
     statics means exit() runs it while both still exist; finalize() finalizes
     the pool.  finalize() is idempotent, so the normal path that calls it
     explicitly is unaffected. */
  GetMemPool();
  static bool at_exit_registered = false;
  if (!at_exit_registered) {
    at_exit_registered = true;
    std::atexit([] { finalize(); });
  }

  if (!GetMemPool().IsInitialized()) {
    GetMemPool().IsInitialized() = true;

    GetMemPool().IsPoolEnabled() = true;

    /* Set pool defaults if environment variables are not set.  The pool lives
       in DefaultMemSpace, which on a GPU is device memory that is reserved in
       full here, once per rank: several ranks sharing one GPU each take this
       much of it, whether or not anything claims from the pool.  At the 8000
       MB this used to be, four ranks asked for 32 GB of a 12 GB GPU, which
       WSL2 pages out to the host rather than refusing, running ume_mpi 20 to
       80 times slower.  MEMORY_POOL_SIZE_MB sets a larger pool where one is
       needed. */
    constexpr unsigned blockSizeBytes = 128;
    constexpr size_t defaultSizeMB = 1024;
    constexpr size_t bytesPerMB = 1024 * 1024;

    const size_t poolSizeMB =
        get_env_size("MEMORY_POOL_SIZE_MB").value_or(defaultSizeMB);
    const size_t poolSizeBytes = poolSizeMB * bytesPerMB;

    GetMemPool().Pool() =
        MemoryPoolAllocation<DefaultMemSpace>(poolSizeBytes, blockSizeBytes);
  }

  ume_is_initialized = true;
}

/* First finalize the memory pool, then Kokkos.
   Idempotent: initialize() registers this with atexit() to cover the drivers
   that exit() out of a parser, so it can run both explicitly and again at
   exit. */
void finalize() {
  if (ume_is_initialized && !ume_is_finalized) {
    GetMemPool().Pool().Finalize();
    Kokkos::finalize();
  }
  ume_is_finalized = true;
}

/* With error condition and backtrace, abort the job (if have MPI)
 * or process exit (if no MPI). This is an asynchronous operation:
 * all calling processes will write to standard out.
 * Finalizes nothing: the memory pool's Finalize asserts that no claims are
 * outstanding, which pool exhaustion leaves behind, and a process about to
 * abort or exit needs neither the pool freed nor Kokkos finalized. */
extern "C" void error_stop(char const msg[]) {
  report_error(msg, true);
  halt();
}

} // namespace Ume
