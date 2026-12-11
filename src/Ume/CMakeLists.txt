# Ume/src/Ume/CMakeLists.txt

#############################################################################
# The basic Ume library
#############################################################################
# Comm_Loopback runs each rank of a decomposition on its own thread.
find_package(Threads REQUIRED)

#set(CMAKE_CXX_CLANG_TIDY
#  clang-tidy;
#  -header-filter=.;
#  -checks=-*,bugprone-*;)

set(UME_INCLUDE_FILES
  Brick_Mesh.hh
  Comm_Buffers.hh
  Comm_Loopback.hh
  Comm_MPI.hh
  Comm_Neighbors.hh
  Comm_Transport.hh
  CSR.hh
  DS_Types.hh
  Datastore.hh
  Entity_Field.hh
  Global_Ids.hh
  Mesh_Base.hh
  Decompose.hh
  Partition.hh
  Partition_Graph.hh
  Partition_Metrics.hh
  Partition_Reorder.hh
  random.hh
  RaggedRight.hh
  SOA_Entity.hh
  SOA_Idx_Corners.hh
  SOA_Idx_Edges.hh
  SOA_Idx_Faces.hh
  SOA_Idx_Mesh.hh
  SOA_Idx_Points.hh
  SOA_Idx_Sides.hh
  SOA_Idx_Zones.hh
  SOA_Idx_Iotas.hh
  Timer.hh
  VecN.hh
  atomic_add.hh
  device_mirror.hh
  face_area.hh
  gradient.hh
  index_map.hh
  mesh_audit.hh
  partition_check.hh
  renumbering.hh
  soa_idx_helpers.hh
  utils.hh
  memory.hh
  array_types.hh
  process_mgmt.hh
  mem_exec_spaces.hh
  )

add_library(Ume
  ${UME_INCLUDE_FILES}
  Brick_Mesh.cc
  Comm_Buffers.cc
  Comm_Loopback.cc
  Comm_MPI.cc
  Comm_Neighbors.cc
  Comm_Transport.cc
  Datastore.cc
  Decompose.cc
  Global_Ids.cc
  # Private to the library, so not in UME_INCLUDE_FILES: not installed.
  Partition_Impl.hh
  Partition.cc
  Partition_BFS.cc
  Partition_Geometric.cc
  Partition_Graph.cc
  Partition_KaHyPar.cc
  Partition_METIS.cc
  Partition_Metrics.cc
  Partition_Reorder.cc
  SOA_Entity.cc
  SOA_Idx_Corners.cc
  SOA_Idx_Edges.cc
  SOA_Idx_Faces.cc
  SOA_Idx_Mesh.cc
  SOA_Idx_Points.cc
  SOA_Idx_Sides.cc
  SOA_Idx_Zones.cc
  SOA_Idx_Iotas.cc
  face_area.cc
  gradient.cc
  index_map.cc
  mesh_audit.cc
  partition_check.cc
  renumbering.cc
  utils.cc
  process_mgmt.cc
  )

# Note: UME_SERIAL and UME_DISCRETE_DEVICE_MEMORY are defined in the top-level
# CMakeLists.txt, so that every target in the project sees the same typedefs
# in mem_exec_spaces.hh.  A project that links an installed Ume has to see
# them too.
if (UME_SERIAL)
  target_compile_definitions(Ume INTERFACE $<INSTALL_INTERFACE:UME_SERIAL>)
endif()
if (UME_DISCRETE_DEVICE_MEMORY)
  target_compile_definitions(Ume INTERFACE
    $<INSTALL_INTERFACE:UME_DISCRETE_DEVICE_MEMORY>)
endif()

# Build option to compile and link with LLVM ASAN/UBSAN for
# developement/debugging purposes only.
option(UME_SANITIZE "Enable LLVM ASAN and UBSAN")
if (UME_SANITIZE)
  if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR "LLVM Sanitizers require an LLVM-based compiler.")
  endif()
  # The ignorelist keeps the integer checks out of libstdc++'s and Kokkos's
  # headers, which wrap unsigned values on purpose (see the file).  It names
  # a file in the source tree, so it is not exported to an installed Ume.
  target_compile_options(Ume PUBLIC
    -fno-omit-frame-pointer
    -fno-optimize-sibling-calls
    -fsanitize=address,undefined,integer,nullability
    -fsanitize-recover=address
    $<BUILD_INTERFACE:-fsanitize-ignorelist=${CMAKE_SOURCE_DIR}/test/ubsan.ignorelist>
  )
  target_link_options(Ume PUBLIC
    -fsanitize=address,undefined,integer,nullability
  )
  message(STATUS "Compiling and linking with ASAN and UBSAN.")
  message(STATUS "  Recommended to have the llvm-symbolizer in PATH.")
endif()

set_target_properties(Ume PROPERTIES
  COMPILE_DEFINITIONS "${COMMON_COMPILE_DEFINITIONS}"
  OUTPUT_NAME "ume"
  )

target_include_directories(Ume
  PUBLIC
  $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/src>
  ${LIBUNWIND_INCLUDE_DIRS}
  ${METIS_INCLUDE_DIRS}
  ${KAHYPAR_INCLUDE_DIRS}
  )

target_link_libraries(Ume
  PUBLIC
  ${COMMON_LINK_LIBRARIES}
  PUBLIC
    Kokkos::kokkos
    Threads::Threads
    )

option(UME_HUGEPAGES "Link with the Huge pages library")
if (UME_HUGEPAGES)
  target_link_options(Ume PUBLIC -lhugetlbfs)
endif()

target_compile_options(Ume
  PRIVATE ${WARNING_FLAGS}
  )

if (Kokkos_ENABLE_CUDA)
  if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    # Clang offload. Note nvcc_wrapper reports as GNU (it wraps the host
    # compiler), so it correctly takes the nvcc branch below.
    target_compile_options(Ume PUBLIC -Wno-unknown-cuda-version -Wno-deprecated-attributes)
    # Clang applies relaxed constexpr by default and rejects
    # --expt-relaxed-constexpr as an unknown argument.
    if (NOT CMAKE_BUILD_TYPE STREQUAL "Release")
      # Clang emits device debug info with plain -g; it has no -G.
      target_compile_options(Ume PUBLIC -g)
    endif()
  else()
    # nvcc + GNU
    target_compile_options(Ume PUBLIC --expt-relaxed-constexpr)
    if (NOT CMAKE_BUILD_TYPE STREQUAL "Release")
      # NVCC requires this to get full device symbols
      target_compile_options(Ume PUBLIC -G)
    endif()
  endif()
endif()

# -----------------------------------------------------------------------
# Library/Header installation section
# -----------------------------------------------------------------------

set(ConfigPackageLocation lib/cmake/Ume)

install(TARGETS Ume
  EXPORT UmeTargets
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
  RUNTIME DESTINATION bin
  INCLUDES DESTINATION include
  )

install(FILES ${UME_INCLUDE_FILES}
  DESTINATION include/Ume
  )

install(EXPORT UmeTargets
  FILE UmeTargets.cmake
  NAMESPACE Ume::
  DESTINATION ${ConfigPackageLocation}
  )

include(CMakePackageConfigHelpers)

write_basic_package_version_file(
    UmeConfigVersion.cmake
    VERSION ${PACKAGE_VERSION}
    COMPATIBILITY AnyNewerVersion
    )

configure_file(UmeConfig.cmake.in UmeConfig.cmake @ONLY)

export(EXPORT UmeTargets
       FILE "${CMAKE_CURRENT_BINARY_DIR}/cmake/UmeTargets.cmake"
       NAMESPACE Ume::
)


install(FILES "${CMAKE_CURRENT_BINARY_DIR}/UmeConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/UmeConfigVersion.cmake"
        DESTINATION ${ConfigPackageLocation}
        )
