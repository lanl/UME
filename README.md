# UME: Unstructured Mesh Explorations

[![Contributor
Covenant](https://img.shields.io/badge/Contributor%20Covenant-2.1-4baaaa.svg)](code_of_conduct.md)


## Description

UME is a collection of data structures and algorithms for parallel
unstructured meshes. It is intended to be used to explore the
co-design space of hardware and software to support computational
fluid dynamics simulation packages.

## Installation

UME is a [CMake](https://cmake.org)-based package written in
C++20. The basic steps for building UME are:
  1. Install external packages; 
  2. Do a cmake configuration step; 
  3. Build the libraries and executables.

UME uses the C++20 `<format>` header, so it needs GCC 13 or later,
or Clang 17 or later. Clang on Linux uses the system's libstdc++,
which then has to come from GCC 13 or later as well. CI builds UME
with ubuntu-24.04's g++ 13, and with clang++ against that runner's
libstdc++.

The primary product of UME is a library and header files, as well as
some example driver executables.

### External Packages

| Package | Version | Needed | CMake option | Without it |
|---|---|---|---|---|
| [CMake](https://cmake.org) | 3.20 or later | always | | |
| [Kokkos](https://kokkos.org) | 4.7.1 or later | always | | |
| A threads library | | always | | |
| MPI | | no | `USE_MPI=YES` | `ume_mpi` is not built |
| [Catch2](https://github.com/catchorg/Catch2) | 3 or later | unless switched off | `USE_CATCH2=NO` | no tests |
| [METIS](https://github.com/KarypisLab/METIS) | tested with 5.1.0 | no | none: used if found | no `metis-*` partitioning methods |
| [Mt-KaHyPar](https://github.com/kahypar/mt-kahypar) | tested with 1.7.1 | no | none: used if found | no `kahypar*` partitioning methods |
| [libunwind](https://www.nongnu.org/libunwind/) | | no | none: used if found | no stack trace in an error report |
| [Doxygen](https://www.doxygen.nl) | | no | none: used if found | no `doxygen` target |
| [libhugetlbfs](https://github.com/libhugetlbfs/libhugetlbfs) | | no | `UME_HUGEPAGES=YES` | |

A Kokkos built with its CUDA backend needs the CUDA toolkit as well,
13.2 or later. `doc/testing.md` explains both minimums, and lists the
stacks UME has been validated on. Doxygen draws its diagrams with `dot`
from [Graphviz](https://graphviz.org) if that is installed.

The files in `cmake/pkgs/` are what find these packages, and are the
authority on this table. Four of the packages have no option: a build
uses each one that CMake can find, and the output of the configuration
step says which those were.

[`scripts/spack-repo/spack.yaml`](scripts/spack-repo/spack.yaml) is a
sample [spack](https://github.com/spack/spack) environment that
installs all of these but libunwind and libhugetlbfs, and
[`scripts/spack-repo/README.md`](scripts/spack-repo/README.md) says how
to use it.

A project that uses an installed UME through `find_package(Ume)` has to
be able to find the same Kokkos, and MPI and Mt-KaHyPar if UME was built
with them.

### CMake Configuration Options

CMake options can be specified either with the interactive `ccmake`
tool, or on the command line of `cmake`, preceded by the `-D`
flag. Package-specific CMake options for UME include:
* `USE_CATCH2=NO` will disable Ctest testing that relies on version 3 
  of the Catch2 testing framework.
* [DEPRECATED] `USE_KOKKOS=YES` will enable Kokkos support, and requires
  Kokkos to be found in the environment. Deprecation note: This option
  does nothing now that Kokkos is always required.
* `USE_MPI=YES` will enable MPI support, and requires MPI compilers
  to be available on the search path.
* `USE_OPENACC=YES` will enable OpenACC support, and requires the
  C++ compiler to support it (UME does not currently use OpenACC).

CMake options that are not package-specific include:
* `UME_SERIAL=YES` will forcefully enable the use of the
  `Kokkos::Serial` execution space. This is orthogonal to `USE_MPI`: it
  chooses the execution space *within* a rank, not how ranks communicate,
  so `UME_SERIAL=YES USE_MPI=YES` — one rank per core with no threading
  underneath — is a supported and tested combination. The two
  configurations give the same answers to within roundoff; they are not
  bit-identical, because `gradzatz` accumulates its point sums with
  `Kokkos::atomic_add` outside the `Kokkos::Serial` space and the order is
  then not fixed.
* `UME_DISCRETE_DEVICE_MEMORY=NO` keeps CUDA allocations in unified
  memory (`Kokkos::CudaUVMSpace`) rather than in discrete device memory
  (`Kokkos::CudaSpace`), the default. It has no effect on other
  backends: HIP and SYCL always use discrete device memory. On a GPU
  without concurrent managed access, such as under WSL2, the kernels
  run far slower in unified memory; see `doc/testing.md`.
* `UME_HUGEPAGES=YES` will link with the [HugeTLB
  Pages](https://www.kernel.org/doc/html/latest/admin-guide/mm/hugetlbpage.html)
  library. If properly configured, this can dramatically speed up the
  performance of the application.
* `UME_SANITIZE=YES` will compile and link with the LLVM Address
  Sanitizer (ASAN) and Undefined Behavior Sanitizer (UBSAN). Note that
  this requires building with a compatible LLVM-based compiler. This
  option is provided for developers. When using this option, it is
  recommended to have the `llvm-symbolizer` in `$PATH`. UBSAN's
  integer checks would also report the unsigned wraparound and
  sign-changing conversions that libstdc++'s and Kokkos's headers do on
  purpose; `test/ubsan.ignorelist` keeps those checks out of those
  headers at build time, through `-fsanitize-ignorelist`, so nothing is
  passed to the tests at run time.
* `UME_MULTIRANK_TESTS=YES` registers the tests that run on two ranks
  under `mpiexec`, and requires `USE_MPI=YES` and `USE_CATCH2=YES`. It is
  off by default, since the ranks connect over a local socket, which a
  sandboxed build may not be allowed to open.

### Build command

```
% cmake -B <build_dir> -DUSE_MPI=YES -DCMAKE_BUILD_TYPE=Release
% cmake --build <build_dir> -j 8      (equivalent to cd <build_dir> && make -j 8)
```

### Building for AMD MI300

Refer to the [this guide](doc/building-mi300.md) on how to build UME for the MI300.

### Generated Executables

After a successful build, two example driver executables will be
generated that are of interest to the general community: `ume_serial`
and `ume_mpi`.  `ume_serial` reads mesh files and computes some derived
mesh variables.  `ume_mpi` is the most realistic: it exercises the
gradient operators found in the `Ume/gradient.hh` header, and exits
with a failure status if the two gradient kernels disagree or either
yields a NaN.  The usage is:
```shell
% ume_serial <filename>
```
Where `<filename>` is the complete file name for an UME binary input
file (distributed separately). Or

```shell
% mpirun -np <n> ume_mpi <prefix>
```
Where there is expected to be a set of files named as if generated
with `sprintf(filename, '%s.%05d.ume', prefix, rank)` for 0 <= rank <
n. 

With `UME_CHECKSUMS=1` in the environment, every rank of `ume_mpi`
also prints a checksum line for each output (the gradients and the face
areas) once the timed sections are over: a weighted sum and a hash of
the bit patterns. Comparing them between two builds checks a change
against the code before it. Only a deterministic run (the same build and
rank count, `OMP_NUM_THREADS=1`, no GPU) can be compared bit for bit;
otherwise compare the sums within a tolerance. See `src/ume_mpi.cc`.

`ume_mpi --field spike|quadratic` chooses the zone field the gradients
are taken of. The default, `spike`, is zero but in one zone of each
rank; `quadratic`, a second-degree polynomial of the zone's center, is
nonzero everywhere, so that a comparison against a serial run checks
every zone and every exchange between ranks. `--dump-grad`,
`--compare` and `--tol` write and check such a serial reference; see
`ume_mpi --help` and `doc/partitioning.md`.

There will also be two utility executables: `txt2bin` and `scale_mesh`.
The `txt2bin` utility takes in an `.umetxt` file and converts it to
a binary representation that is ingestible by Ume.
```shell
% txt2bin <infile> <filename>
```
Where `<infile>` is the complete file name for an UME text input
file and `<filename>` is the name of the UME binary file to be 
used by UME.

The `scale_mesh` utility takes in an UME binary input file and 
increases the size of the mesh by a user-chosed factor. The scaling
factor is currently constrained to be a factor of 2.
```shell
% scale_mesh <prefix> 8
```
Where `<filename>` is the base file name for a set of UME binary input
files.

You can also run `scale_mesh` with MPI
```
% mpirun -np <n> scale_mesh <prefix> 8
```
### Run gradient kernel multiple times

By default, all the kernels is run once. There is an option to run these kernels in `ume_mpi` multiple times to increase the computations for benchmarking purposes using command line argument. 

```shell
 % mpirun -np <n> ume_mpi <prefix> -i <number of iterations>
 ```

## Project Name

"Ume" is also the romanization of the Japanese word for "plum" (梅, or
うめ).  Sort of pronounced in English as if you were asking the
question "oo-meh?"


## Authors

UME was created by Paul Henning (<phenning@lanl.gov>).

UME is currently maintained by:
Austin Bullock (<abullock@lanl.gov>)
Sumathi Lakshmiranganatha (<sumathil@lanl.gov>)
Jered Dominguez-Trujillo (<jereddt@lanl.gov>)

## Release

UME is released as open source under a BSD-3 License.  For more
details, please see the [LICENSE.md](LICENSE.md) and
[NOTICE.md](NOTICE.md) files.

`LANL C23016`

&copy; 2023. Triad National Security, LLC. All rights reserved.
