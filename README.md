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

UME needs Kokkos 4.7.1 or later and, for a CUDA build, CUDA 13.2 or
later; `doc/testing.md` explains why, and lists the stacks it has been
validated on.

The primary product of UME is a library and header files, as well as
some example driver executables.

### External Packages

UME relies on several external packages. These can be installed easily
using the [spack](https://github.com/spack/spack) package
manager. The spack specs for all packages are:
```yaml
spack:
  specs:
    - catch2
    - cmake
    - doxygen
    - git
    - graphviz
    - kokkos@4.7.1:+openmp std=20
    - openmpi
  packages:
    catch2:
      require: '@3:'
```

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
  `Kokkos::Serial` execution space.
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
and `ume_mpi`.  Each exercises the gradient operators found in the
`Ume/gradient.hh` headers.  The MPI version `ume_mpi` is the most
realistic. The usage is:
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
