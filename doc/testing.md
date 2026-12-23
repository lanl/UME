# UME software stack

The purpose of this document is to record the validated combinations of
the UME software stack. Every listed collection has passed all unit
tests and successfully ran the `ume_mpi` executable with a single-rank
performance mesh of the following form:

```
Mesh Stats
-------------------------------
        Input version: 20250722
        Decomposed Rank 0 (1/1)
        Point dimensions: 3
        Coordinate system: Cartesian
        Iotas dumped: false
        Points: 2146689
        Zones: 2195456 2195456
        Sides: 50724864 50724864
        Edges: 6390144
        Faces: 6340608
        Corners: 17170432 17170432
        Iotas: 0 0
```

The unit tests and `ume_mpi` executable were ran in both debug and
release builds and always with `-DUME_SANITIZE=NO` and `-DUME_SERIAL=NO`
for each enumerated version of Kokkos for each software stack.

## Minimum versions

UME now requires Kokkos 4.7.1 or later and, for a CUDA build, CUDA 13.2
or later, and its CMake configuration stops with an error on anything
older (`cmake/pkgs/KokkosSupport.cmake`):

- Kokkos 4.7.0 and older do not compile against CUDA 13, whose
  `cudaGraphAddDependencies` and `cudaMemPrefetchAsync` take different
  arguments. Kokkos 4.7.1 is the first release that supports CUDA 13
  ([kokkos#8298](https://github.com/kokkos/kokkos/pull/8298)).
- With CUDA 12.6 (GH200, Clang 22.1.8, Kokkos 4.7.0 and 4.7.1), the
  Debug build fails five tests that unpack communication
  buffers on the device (`comm buffers: device and host unpacking agree
  for every op`, `comm buffers: pack and unpack run where the field is
  newest`, each for `DBLA_T` and `VEC3A_T`, and `entity comm: a
  device-side exchange follows the neighbor lists`) with
  `cudaErrorIllegalAddress`, while the Release build passes. With CUDA
  13.2 (the SLES 15-SP7 GH200 stack below), every test passes in both
  builds with Kokkos 4.7.1, 5.0.0, 5.0.2 and 5.1.1. The cause under CUDA
  12.6 has not been identified.

The stacks below that list CUDA 12 or a Kokkos older than 4.7.1 were
validated before UME kept its fields in device memory, and are kept as a
record; they do not meet these minimums.

An older CMake may not find CUDA 13's CCCL headers, which moved to
`targets/<arch>/include/cccl`; Kokkos 5.1.1 then fails with
`'cuda/std/cmath' file not found`. CMake's
`FindCUDAToolkit` learns that directory by parsing the `SYSTEM_INCLUDES`
that `nvcc -v` prints, which CMake 3.29.6 does not do. With such a CMake,
add `-isystem $CUDA_HOME/targets/<arch>/include/cccl` (`sbsa-linux` on
Grace) to `CMAKE_CXX_FLAGS` when configuring both Kokkos and UME.

## x86_64

```
OS: Red Hat Enterprise Linux 8.10 (Ootpa)
Kernel: 4.18.0-553
ldd (GNU libc) 2.28
CPU: Intel(R) Xeon(R) CPU E5-2660 v3 @ 2.60GHz
GPU: Tesla V100S-PCIE-32GB
Host/MPI compiler: g++ (GCC) 13.2.0
Device compiler: NVIDIA (R) Cuda compiler driver, release 12.9, V12.9.86
CUDA Runtime (cudart): 12.9.79
NVIDIA Linux Driver: 575.57.08
Kokkos: 4.6.2, 4.7.0, 4.7.1, 5.0.0, 5.0.2, 5.1.1
MPI: OpenMPI v4.1.6 (MPI 3.1)
```
Supporting documentation:  
[https://docs.nvidia.com/cuda/archive/12.9.1/cuda-installation-guide-linux/index.html#id60](https://docs.nvidia.com/cuda/archive/12.9.1/cuda-installation-guide-linux/index.html#id60)  
[https://docs.nvidia.com/cuda/archive/12.9.1/cuda-installation-guide-linux/index.html#id61](https://docs.nvidia.com/cuda/archive/12.9.1/cuda-installation-guide-linux/index.html#id61)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8)

```
OS: Fedora Linux 46 (WSL2)
Kernel: 6.18.54.1-microsoft-standard-WSL2
ldd (GNU libc) 2.44.9000
CPU: 13th Gen Intel(R) Core(TM) i9-13950HX
GPU: NVIDIA RTX 3500 Ada Generation Laptop GPU (12 GB, sm_89)
Host/MPI compiler: g++ (GCC) 15.3.1, under Kokkos' nvcc_wrapper
Device compiler: NVIDIA (R) Cuda compiler driver, release 13.2, V13.2.86
CUDA Runtime (cudart): 13.2.86
NVIDIA Windows Driver: 597.16 (reports CUDA 13.2 to WSL)
Kokkos: 5.1.1
MPI: Intel(R) MPI 2021.18.1 (MPI 4.1)
```
Supporting documentation:  
[https://docs.nvidia.com/cuda/archive/13.2.1/cuda-installation-guide-linux/index.html#id59](https://docs.nvidia.com/cuda/archive/13.2.1/cuda-installation-guide-linux/index.html#id59)  
[https://docs.nvidia.com/cuda/archive/13.2.1/cuda-installation-guide-linux/index.html#id60](https://docs.nvidia.com/cuda/archive/13.2.1/cuda-installation-guide-linux/index.html#id60)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8)

NOTE: This is a WSL2 stack, where `libcuda.so` is injected by the Windows
host driver rather than installed in the distribution; `nvidia-smi` reports
the Windows driver version, and the CUDA version it supports is what has to
match the toolkit. A host driver older than the toolkit fails every runtime
call with `cudaErrorInsufficientDriver` while still compiling and linking.

NOTE: Three details of this stack are specific to it:

- Kokkos was built with `nvcc_wrapper` rather than Clang. Both configure
  and build, but `src/Ume/CMakeLists.txt` passes NVCC-only options when
  `Kokkos_ENABLE_CUDA` is set, which Clang rejects, so the Kokkos build and
  the Ume build have to agree on the compiler family.
- `NVCC_WRAPPER_DEFAULT_COMPILER=/usr/bin/g++-15` is required. The default
  `g++` is 16.2.1, whose libstdc++ headers NVCC 13.2 cannot parse
  (`char8_t` and `requires` come back undefined from `<type_traits>`).
- `-DCMAKE_CXX_FLAGS=-allow-unsupported-compiler` is required. NVCC 13.2
  rejects g++ newer than 15, and 15.3.1 trips that check even though 15 is
  nominally supported.

NOTE: `DefaultMemSpace` is `CudaSpace` by default, and `CudaUVMSpace` with
`-DUME_DISCRETE_DEVICE_MEMORY=NO`; Kokkos defines `KOKKOS_HAS_SHARED_SPACE`
whenever CUDA is enabled, whatever `Kokkos_ENABLE_IMPL_CUDA_UNIFIED_MEMORY` is
set to, so that option is what decides (see `src/Ume/mem_exec_spaces.hh`; a
test checks that it took effect). Both are covered on this stack, and a
change to how fields move between host and device has to pass in both:

- `CudaSpace` is the only configuration that shows a missing copy between
  host and device. The Datastore's array fields are `DualView`s; a host-only
  build and `CudaUVMSpace` each keep a field's two sides in one allocation
  both can reach, while under `CudaSpace` a forgotten mark or sync leaves one
  side stale, or the host dereferencing a device pointer.
- Under `CudaUVMSpace` a field's host side is managed memory, so no copy is
  ever made, and `host_read()` and the other host helpers fence before handing
  it out: on this GPU (no `concurrentManagedAccess`) the host must not touch
  managed memory while a kernel is running.

The memory pool that `Ume::initialize()` reserves in `DefaultMemSpace` is
device memory under `CudaSpace`, reserved in full once per rank. It defaulted
to 8000 MB, so four ranks asked for 32 GB of this 12 GB GPU; WSL2 does not
refuse the oversubscription but pages device memory out to the host, and
`ume_mpi` on the four-rank AggAdv mesh ran 20 to 80 times slower (16 s rather
than 0.1 s for `gradzatz`). The default is now 1024 MB, and
`MEMORY_POOL_SIZE_MB` sets another size; at 512 MB the four-rank run was as
fast as under `CudaUVMSpace` or faster, with identical output (measured
before the gradients became arrays; see below).

Under `CudaUVMSpace` the kernels are far slower on this stack, so it is for
experiments, not for timings. With `ume_mpi -i 10` on the single-rank AggAdv
mesh (medians of five runs, `MEMORY_POOL_SIZE_MB=1024`), `gradzatz` takes
3.6 s per iteration under `CudaUVMSpace` against 8.2 ms under `CudaSpace`,
and the face areas 280 ms against 4.3 ms, with the same results to within
GPU rounding (`UME_CHECKSUMS` sums agree to 4e-16 relative). Nsight
Systems shows no copies in either; the same kernels take about 285 times as
long (3275 ms against 11.5 ms per iteration). The cost is in kernels that
touch managed memory -- those that write it most of all -- and it recurs on
every launch, not only at first touch. Nsight Systems records no
unified-memory events on WSL2, so that is inferred from the kernel and
synchronization times rather than observed. A GPU with
`concurrentManagedAccess`, such as a recent data-center GPU under Linux, may
behave quite differently; on the SLES 15-SP7 GH200 stack it does (see that
entry).

```
OS: Red Hat Enterprise Linux 8.10 (Ootpa), TOSS 4
Kernel: 4.18.0-553.186.1.1toss.t4
ldd (GNU libc) 2.28
CPU: AMD Instinct MI300A Accelerator (Zen 4, 24 cores per APU)
GPU: AMD Instinct MI300A (gfx942:sramecc+:xnack+, x4), SPX mode
Host/MPI compiler: AMD clang version 19.0.0 (ROCm 6.4.2)
Device compiler: AMD clang version 19.0.0 (ROCm 6.4.2)
HIP Runtime: 6.4.43484
AMD GPU Driver: 6.19.14
Kokkos: 4.7.1, 5.0.0, 5.0.2, 5.1.1 (Kokkos_ARCH_AMD_GFX942_APU)
MPI: Cray MPICH 8.1.33 (MPI 3.1)
```

NOTE: The tests ran with `HSA_XNACK=1`, against a HIP-only Kokkos (Serial
as the host backend) built with `-DKokkos_ARCH_AMD_GFX942_APU=ON`, which
makes Kokkos treat `HIPSpace` as host-accessible: on an APU the CPU and the
GPU share one memory. `UME_DISCRETE_DEVICE_MEMORY` has no effect on HIP.

NOTE: With `ume_mpi -i 10` on the single-rank AggAdv mesh (medians of five
interleaved runs, `MEMORY_POOL_SIZE_MB=1024`, Kokkos 5.1.1 with the OpenMP
host backend), `gradzatz` takes 5.08 ms per iteration with Kokkos built
for the APU against 5.66 ms with `-DKokkos_ARCH_AMD_GFX942` (for a discrete
GPU), and 3.73 against 4.53 ms on the four-rank mesh with a GPU per rank;
the output agrees with the host-only build to 2.1e-14 relative either way.
The APU build costs elsewhere, though: with four ranks sharing one GPU, the
host-side `gradzatz_invert` takes 17.4 ms against 6.0 ms, and a single-rank
run takes about 35,000 major page faults and 11 more CPU-seconds of system
time, outside the timed sections.

## aarch64

```
OS: Red Hat Enterprise Linux 9.7 (Plow)
Kernel: 5.14.0-611.54.1
ldd (GNU libc) 2.34
CPU: Neoverse-V2
GPU: NVIDIA GH200 480GB
Host/MPI compiler: g++ (GCC) 13.2.0
Device compiler: NVIDIA (R) Cuda compiler driver, 13.2, V13.2.78
CUDA Runtime (cudart): 13.2.75
NVIDIA Linux Driver: 595.71.05
Kokkos: 4.7.1, 5.0.0, 5.0.2, 5.1.1
MPI: OpenMPI v4.1.5 (MPI 3.1)
```
Supporting documentation:  
[https://docs.nvidia.com/cuda/archive/13.2.1/cuda-installation-guide-linux/index.html#id59](https://docs.nvidia.com/cuda/archive/13.2.1/cuda-installation-guide-linux/index.html#id59)  
[https://docs.nvidia.com/cuda/archive/13.2.1/cuda-installation-guide-linux/index.html#id60](https://docs.nvidia.com/cuda/archive/13.2.1/cuda-installation-guide-linux/index.html#id60)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8)

```
OS: Red Hat Enterprise Linux 9.7 (Plow)
Kernel: 5.14.0-611.54.1
ldd (GNU libc) 2.34
CPU: Neoverse-V2
GPU: NVIDIA GH200 480GB
Host/MPI compiler: g++ (GCC) 13.2.0
Device compiler: NVIDIA (R) Cuda compiler driver, 12.8, V12.8.93
CUDA Runtime (cudart): 12.8.57
NVIDIA Linux Driver: 595.71.05
Kokkos: 4.6.2, 4.7.0, 4.7.1, 5.0.0, 5.0.2, 5.1.1
MPI: OpenMPI v4.1.5 (MPI 3.1)
```
Supporting documentation:  
[https://docs.nvidia.com/cuda/archive/12.8.1/cuda-installation-guide-linux/index.html#id47](https://docs.nvidia.com/cuda/archive/12.8.1/cuda-installation-guide-linux/index.html#id47)  
[https://docs.nvidia.com/cuda/archive/12.8.1/cuda-installation-guide-linux/index.html#id48](https://docs.nvidia.com/cuda/archive/12.8.1/cuda-installation-guide-linux/index.html#id48)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8)

NOTE: This combination of Cuda runtime and NVIDIA drivers are
incompatible according to the documentation.

```
OS: SLES 15-SP5
Kernel: 5.14.21-150500.55
ldd (GNU libc) 2.31
CPU: Neoverse-V2
GPU: NVIDIA GH200 120GB (x4)
Host/MPI compiler: g++ (GCC) 12.3.0
Device compiler: NVIDIA (R) Cuda compiler driver, 12.6, V12.6.20
CUDA Runtime (cudart): 12.6.37
NVIDIA Linux Driver: 560.35.03
Kokkos: 4.6.2, 4.7.0, 4.7.1, 5.0.0, 5.0.2, 5.1.1
MPI: MPICH v8.1.30 (MPI 3.1)
```
Supporting documentation:  
[https://docs.nvidia.com/cuda/archive/12.6.0/cuda-installation-guide-linux/index.html#id10](https://docs.nvidia.com/cuda/archive/12.6.0/cuda-installation-guide-linux/index.html#id10)
[https://docs.nvidia.com/cuda/archive/12.6.0/cuda-installation-guide-linux/index.html#id11](https://docs.nvidia.com/cuda/archive/12.6.0/cuda-installation-guide-linux/index.html#id11)
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8)

```
OS: SLES 15-SP5
Kernel: 5.14.21-150500.55
ldd (GNU libc) 2.31
CPU: Neoverse-V2
GPU: NVIDIA GH200 120GB (x4)
Host/MPI compiler: g++ (GCC) 13.2.0
Device compiler: NVIDIA (R) Cuda compiler driver, 12.6, V12.6.20
CUDA Runtime (cudart): 12.6.37
NVIDIA Linux Driver: 560.35.03
Kokkos: 4.6.2, 4.7.0, 4.7.1, 5.0.0, 5.0.2, 5.1.1
MPI: OpenMPI v5.0.6 (MPI 3.1)
```
Supporting documentation:  
[https://docs.nvidia.com/cuda/archive/12.6.0/cuda-installation-guide-linux/index.html#id10](https://docs.nvidia.com/cuda/archive/12.6.0/cuda-installation-guide-linux/index.html#id10)
[https://docs.nvidia.com/cuda/archive/12.6.0/cuda-installation-guide-linux/index.html#id11](https://docs.nvidia.com/cuda/archive/12.6.0/cuda-installation-guide-linux/index.html#id11)
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id7)  
[https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html#id8)

```
OS: SLES 15-SP5
Kernel: 5.14.21-150500.55
ldd (GNU libc) 2.31
CPU: Neoverse-V2
GPU: NVIDIA GH200 120GB (x4)
Host/MPI compiler: clang version 21.1.8
Device compiler: clang version 21.1.8
CUDA Runtime (cudart): 12.6.37
NVIDIA Linux Driver: 560.35.03
Kokkos: 4.6.2, 4.7.0, 4.7.1, 5.0.0, 5.0.2, 5.1.1
MPI: OpenMPI v5.0.6 (MPI 3.1)
```

```
OS: Red Hat Enterprise Linux 9.7 (Plow)
Kernel: 5.14.0-611.54.1
ldd (GNU libc) 2.34
CPU: Neoverse-V2
GPU: NVIDIA GH200 480GB
Host/MPI compiler: clang version 22.1.8
Device compiler: clang version 22.1.8
CUDA Runtime (cudart): 13.2.75
NVIDIA Linux Driver: 595.71.05
Kokkos: 4.7.1, 5.0.0, 5.0.2
MPI: OpenMPI v4.1.5 (MPI 3.1)
```

```
OS: SLES 15-SP5
Kernel: 5.14.21-150500.55
ldd (GNU libc) 2.31
CPU: Neoverse-V2
GPU: NVIDIA GH200 120GB (x4)
Host/MPI compiler: clang version 22.1.8
Device compiler: clang version 22.1.8
CUDA Runtime (cudart): 12.6.37
NVIDIA Linux Driver: 560.35.03
Kokkos: 4.6.2, 4.7.0, 4.7.1, 5.0.0, 5.0.2, 5.1.1
MPI: OpenMPI v5.0.6 (MPI 3.1)
```

```
OS: SLES 15-SP7
Kernel: 6.4.0-150700.53.90-64kb
ldd (GNU libc) 2.38
CPU: Neoverse-V2
GPU: NVIDIA GH200 120GB (x4)
Host/MPI compiler: clang version 22.1.8
Device compiler: clang version 22.1.8
CUDA Runtime (cudart): 13.2.51
NVIDIA Linux Driver: 595.71.05
Kokkos: 4.7.1, 5.0.0, 5.0.2, 5.1.1
MPI: OpenMPI v5.0.6 (MPI 3.1)
```

NOTE: Kokkos 5.1.1 needs `-isystem $CUDA_HOME/targets/sbsa-linux/include/cccl`
in `CMAKE_CXX_FLAGS`, for Kokkos and for UME, with this stack's CMake
(3.29.6); see "Minimum versions". The kernel uses 64 KiB pages.

NOTE: Unlike the WSL2 stack, `CudaUVMSpace` is as fast as `CudaSpace`
here with one rank, and within a factor of two with four. These GPUs
report `concurrentManagedAccess`, pageable memory access through the host
page tables, and host-native atomics. With `ume_mpi -i
10` on the single-rank AggAdv mesh (medians of five interleaved runs,
`MEMORY_POOL_SIZE_MB=1024`, Kokkos 5.1.1), `gradzatz` takes 1.34 ms per
iteration under `CudaUVMSpace` against 1.35 ms under `CudaSpace`, and the
face areas 0.61 ms in both. On the four-rank mesh with a GPU per rank it
takes 1.05 ms against 0.80 ms, and with the four ranks sharing one GPU
12.75 ms against 7.27 ms. The `UME_CHECKSUMS` sums agree with the
host-only build to 2.1e-14 relative. Over a whole four-rank `-i 11` run,
Nsight Systems traces at most 126 GPU page faults and 53 MB of
device-to-host migration, summed over the ranks, and none host-to-device;
as far as Nsight can see, the managed fields stay where they are.

## Tests whose failure needs a Debug build

Some regression tests catch the defect they guard against only in a
Debug build. Without the fix, the code has undefined behavior that a
Debug build stops at, but that an optimized build may run through and
still produce the expected output. So a passing Release build (the
`release` cell of `.github/workflows/ci.yml`) says nothing about these
tests; only the Debug builds do.

- A libstdc++ assertion (`_GLIBCXX_ASSERTIONS`, which g++ 15 and later
  define at `-O0`, and which the Debug cells of the CI define for its
  older g++):
  - `comm MPI: exchange with empty remotes and map virtual ranks`
    (MPI builds only): `&buf[offset]` one past the end of the buffer,
    for a remote with no elements.
  - `an empty mesh can still derive its variables`: `&v[0]` on an
    empty vector.
  - `MemoryPoolAllocation releases a claim that is not the last`: an
    index past the end of the list of claims.
  - `entity index ranges are empty on an empty entity`: an `iota_view`
    whose bound is below its start.
  - `txt2bin_truncated_input`: `back()` on an empty string. Without
    the assertion, the code reads the byte before the buffer and
    usually prints the same message, so the test passes without the fix.
- A fill pattern standing in for uninitialized storage. At `-O2` the
  compiler may delete the fill as a dead store:
  - `mesh: default construction sets every header scalar`: a `Mesh`
    constructed with placement new over storage filled with `0xA5`.
  - `std::string binary read from an empty stream`,
    `vector<int> binary read from an empty stream`,
    `Neighbors binary read from a stream that ends after the tag` and
    `vector<Entity::Subset> binary read from an empty stream`:
    `scribble_stack()` writes `0xA5` where the next call's locals will
    be, which is reliable only at `-O0`.
- An `assert`:
  - `error_stop_pool_exhausted`: the memory pool's `Finalize` asserts
    that no claims are outstanding. When `error_stop` finalized before
    printing, a Debug build died at that assertion before printing its
    message; under `NDEBUG` the message still printed. Any `Finalize`
    on the error path, explicit or from a static destructor that
    `std::exit` runs, is the same red: a Debug build dies on `SIGABRT`
    instead of exiting with a failure status, and under `NDEBUG` the
    probe still exits 1.
  - `ume_mpi_interior_zones_in_lower_half` (MPI builds only): the
    search for an interior zone ran off the end of the zone range,
    which a Debug build asserted on.
- A signed overflow:
  - `scale_mesh_bad_scale_-2147483648`: the power-of-2 check
    `scale & (scale - 1)` accepted the most negative `int` only because
    `scale - 1` wraps around, which `-O0` does and an optimizer is not
    required to do.

The other `error_stop` test, `error_stop_mpi_abort_returns` (MPI builds
with a static `Ume` only), needs no Debug build. Its probe defines an
`MPI_Abort` that returns `MPI_SUCCESS`, which the MPI standard allows;
when `halt()` exited only on an `MPI_Abort` that failed, `error_stop`
returned to the probe, which exited 0, at every optimization level.
