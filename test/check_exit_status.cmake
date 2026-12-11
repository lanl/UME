# Ume/test/check_exit_status.cmake
#
#   cmake -DPROGRAM=<path> [-DARGS=<;-list of arguments>]
#         [-DLAUNCHER=<;-list>] [-DENV=<;-list of NAME=VALUE>]
#         -DSTATUS=<n|nonzero|failure> -DEXPECT=<regex> [-DREJECT=<regex>]
#         -P check_exit_status.cmake
#
# Runs PROGRAM with ARGS, behind the LAUNCHER command if one is given
# (`mpiexec;-n;2`, say), with each NAME=VALUE of ENV set in its environment,
# and requires that its exit status satisfy STATUS, that its combined stdout
# and stderr match EXPECT, and, if REJECT is set, that they do not match
# REJECT.  STATUS is one of
#
#   <n>      that exit status exactly;
#   nonzero  a numeric exit status other than 0, so that death by a signal,
#            which execute_process reports as text, is a failure;
#   failure  anything but 0, death by a signal included.
#
# nonzero is for a program that has to leave through its own exit path:
# error_stop has to leave through halt(), which exits with EXIT_FAILURE when
# MPI is not initialized, and not die on the memory pool's assertion that no
# claims are outstanding, whether before halt() or in a static destructor on
# the way out.  failure is for a program whose status on a failure is not its
# own: the status of an aborted MPI job belongs to the launcher and the MPI
# library.
# A script rather than PASS_REGULAR_EXPRESSION on the program itself: ctest
# ignores the exit status of a test that sets a pass expression, and a program
# that reports a failure has to exit with a failure status as well as print it.
# Each refusal starts its sentence on a line of its own, so that message()'s
# line wrapping does not split the words the self-tests in CMakeLists.txt
# match.

cmake_minimum_required(VERSION 3.20)

foreach(var IN ITEMS PROGRAM STATUS EXPECT)
  if(NOT DEFINED ${var})
    message(FATAL_ERROR "check_exit_status.cmake: ${var} is not set")
  endif()
endforeach()
if(NOT STATUS MATCHES "^([0-9]+|nonzero|failure)$")
  message(FATAL_ERROR "check_exit_status.cmake: STATUS \"${STATUS}\" "
    "is not a number, nonzero or failure")
endif()

foreach(setting IN LISTS ENV)
  if(NOT setting MATCHES "^([^=]+)=(.*)$")
    message(FATAL_ERROR
      "check_exit_status.cmake: ENV holds \"${setting}\", not NAME=VALUE")
  endif()
  set(ENV{${CMAKE_MATCH_1}} "${CMAKE_MATCH_2}")
endforeach()

execute_process(
  COMMAND ${LAUNCHER} "${PROGRAM}" ${ARGS}
  RESULT_VARIABLE status
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err
  TIMEOUT 60
  )

string(JOIN " " run ${ENV} ${LAUNCHER} "${PROGRAM}" ${ARGS})
set(log "exit status: ${status}\n--- stdout ---\n${out}\n--- stderr ---\n${err}")

if(STATUS STREQUAL "nonzero")
  if(NOT status MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "${run}\ndid not exit with a nonzero status\n${log}")
  endif()
elseif(STATUS STREQUAL "failure")
  if(status STREQUAL "0")
    message(FATAL_ERROR "${run}\ndid not fail\n${log}")
  endif()
elseif(NOT status STREQUAL "${STATUS}")
  message(FATAL_ERROR "${run}\ndid not exit ${STATUS}\n${log}")
endif()
if(NOT "${out}${err}" MATCHES "${EXPECT}")
  message(FATAL_ERROR "${run}\noutput does not match \"${EXPECT}\"\n${log}")
endif()
if(DEFINED REJECT AND "${out}${err}" MATCHES "${REJECT}")
  message(FATAL_ERROR "${run}\noutput matches \"${REJECT}\"\n${log}")
endif()
message(STATUS "${run} exited as expected (${status})")
