
# Optional support for the METIS graph partitioner.
#
# METIS 5.1+ is Apache-2.0.  ParMETIS is *not* freely redistributable for
# commercial use and must not be added.

include(pkgs/helpers)
SimplePkg(METIS metis.h metis)
if (METIS_NOT_FOUND)
  set(COMMON_COMPILE_DEFINITIONS
    ${COMMON_COMPILE_DEFINITIONS}
    NO_METIS
    )
  set(METIS_INCLUDE_DIRS "")
  message(STATUS "Partitioning: no METIS, so the metis-* methods are absent")
else()
  list(APPEND COMMON_LINK_LIBRARIES ${METIS_LIBRARIES})
  message(STATUS "Partitioning: METIS is available (${METIS_LIBRARIES})")
endif()
