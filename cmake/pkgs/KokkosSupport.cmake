# The minimum versions, Kokkos 4.7.1 and CUDA 13.2, and why: doc/testing.md.
find_package(Kokkos 4.7.1 REQUIRED)
message(STATUS "Found Kokkos: ${Kokkos_DIR} (version \"${Kokkos_VERSION}\")")

set(COMMON_LINK_LIBRARIES Kokkos::kokkos)
# Link CUDART for CUDA backend
if(Kokkos_ENABLE_CUDA)
  find_package(CUDAToolkit REQUIRED)
  if(CUDAToolkit_VERSION VERSION_LESS 13.2)
    message(FATAL_ERROR "UME needs CUDA 13.2 or later, and found "
      "${CUDAToolkit_VERSION} in ${CUDAToolkit_BIN_DIR} (see doc/testing.md).")
  endif()
  list(APPEND COMMON_LINK_LIBRARIES CUDA::cudart)
  message(STATUS "Kokkos CUDA backend detected - linking CUDA::cudart")
endif()

set(COMMON_COMPILE_DEFINITIONS
  ${COMMON_COMPILE_DEFINITIONS}
  )
