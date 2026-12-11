# Ume/CMakeLists.txt
cmake_minimum_required(VERSION 3.20)

# Add our cmake include directory to the search path
set(LAP_CMAKE_DIR "${CMAKE_SOURCE_DIR}/cmake")
set(CMAKE_MODULE_PATH ${LAP_CMAKE_DIR} ${CMAKE_MODULE_PATH})
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(DisableIntree)

project(UME VERSION 1.0.0 LANGUAGES CXX)

include(GNUInstallDirs)

include(BuildType)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED on)

# Build option to force the use of the Kokkos::Serial backend.  This has to be
# set here, before any subdirectory is added, so that the library, the drivers
# and the tests all agree: UME_SERIAL changes the DevExecSpace/HostExecSpace
# typedefs in mem_exec_spaces.hh, and a mismatch between translation units is
# an ODR violation.
option(UME_SERIAL "Enable the Kokkos::Serial backend")
if (UME_SERIAL)
  add_compile_definitions(UME_SERIAL)
  message(STATUS "Using the Kokkos::Serial backend.")
endif()

# Build option to keep CUDA allocations in discrete device memory (CudaSpace),
# the default, rather than in CudaUVMSpace.  The Datastore's array fields are
# DualViews, which copy between their host and device sides only when one is
# stale, so unified memory buys them nothing; it costs page migration, and on
# a GPU without concurrentManagedAccess the host must not touch it while a
# kernel runs.  Kokkos defines KOKKOS_HAS_SHARED_SPACE whenever CUDA is
# enabled, so this option, not Kokkos, is what decides.  Set here for the same
# reason as UME_SERIAL: it changes DefaultMemSpace in mem_exec_spaces.hh.  It
# has no effect without CUDA.
option(UME_DISCRETE_DEVICE_MEMORY
  "Keep CUDA allocations in CudaSpace rather than CudaUVMSpace" ON)
if (UME_DISCRETE_DEVICE_MEMORY)
  add_compile_definitions(UME_DISCRETE_DEVICE_MEMORY)
  message(STATUS "Using discrete device memory (CudaSpace) under CUDA.")
endif()

include(pkgs/Catch2Support)
include(pkgs/DoxygenSupport)
include(pkgs/KokkosSupport)
include(pkgs/MPISupport)
include(pkgs/OpenACCSupport)
include(pkgs/libunwindSupport)
include(pkgs/METISSupport)
include(pkgs/KaHyParSupport)

add_subdirectory(src)

if(USE_CATCH2)
  add_subdirectory(test)
endif()
