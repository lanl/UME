
# Optional support for the Mt-KaHyPar hypergraph partitioner.
#
# Mt-KaHyPar is MIT-licensed.  The original KaHyPar is GPL-3 and must not be
# added; UME is BSD-3.
#
# The config package does not set INTERFACE_INCLUDE_DIRECTORIES on its
# imported target, so the header directory is found separately.

find_package(MtKaHyPar CONFIG QUIET)

if (MtKaHyPar_FOUND)
  get_filename_component(KAHYPAR_PREFIX "${MtKaHyPar_DIR}/../../.." ABSOLUTE)
  find_path(KAHYPAR_INCLUDE_DIRS mtkahypar.h
    HINTS "${KAHYPAR_PREFIX}/include")
endif()

if (MtKaHyPar_FOUND AND KAHYPAR_INCLUDE_DIRS)
  set(KAHYPAR_NOT_FOUND FALSE)
  list(APPEND COMMON_LINK_LIBRARIES MtKaHyPar::mtkahypar)
  message(STATUS
    "Partitioning: Mt-KaHyPar ${MtKaHyPar_VERSION} is available (${MtKaHyPar_DIR})")
else()
  set(KAHYPAR_NOT_FOUND TRUE)
  set(COMMON_COMPILE_DEFINITIONS
    ${COMMON_COMPILE_DEFINITIONS}
    NO_KAHYPAR
    )
  set(KAHYPAR_INCLUDE_DIRS "")
  message(STATUS "Partitioning: no Mt-KaHyPar, so the kahypar* methods are absent")
endif()
