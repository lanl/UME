# Ume/test/CMakeLists.txt

# test/ links the targets src/ defines and may gate on the variables the
# pkgs/ modules set.  Added any earlier, it sees neither on a fresh configure
# and reads the variables back from the cache on a reconfigure.
if(NOT TARGET Ume)
  message(FATAL_ERROR
    "test/ must be added after src/, from the top-level CMakeLists.txt")
endif()

#############################################################################
# What this suite covers on this machine
#############################################################################
# A test that cannot run on this machine is not registered -- an unguarded
# add_test does not skip, it fails with `Unable to find executable` -- and
# every optional-feature guard reports which way it went with a
# message(STATUS), so each configuration says what it covered.
#
# The guards can test src/ targets and pkgs/ variables on a fresh configure
# because this directory is added after add_subdirectory(src).

# UME standard tests

# custom_main.cc, not Catch2WithMain: the Datastore holds Kokkos views now, so
# the comm tests allocate one and Kokkos has to be up. Without it, constructing
# a view aborts with "is being constructed before initialize() has been
# called". Ume::initialize does not touch MPI -- Comm::MPI still does its own
# MPI_Init -- so the MPI cases below are unaffected.
add_executable(ume_tests
  test_comm_buffers.cc
  test_datastore.cc
  test_entity_comm.cc
  test_gradient.cc
  test_io.cc
  test_utils.cc
  test_vecn.cc
  custom_main.cc
)

target_link_libraries(ume_tests PRIVATE
  Ume Catch2::Catch2)

# HAVE_MPI, among others: test_comm_buffers.cc exchanges through Comm::MPI when
# the library was built with it.
target_compile_definitions(ume_tests PRIVATE ${COMMON_COMPILE_DEFINITIONS})

# CTest's default timeout is 1500 s (DART_TESTING_TIMEOUT, which the
# include(CTest) in cmake/pkgs/Catch2Support.cmake sets): a case that hangs, or
# that allocates without bound on a corrupt length, would hold the run for 25
# minutes before it failed.
# SKIP_RETURN_CODE: a Catch2 run whose every case called SKIP() exits 4, and
# ctest reads that as a failure unless told otherwise.  Catch2 3.5 and later
# set the property from catch_discover_tests themselves; 3.4, which
# ubuntu-24.04 packages and CI builds against, does not.
catch_discover_tests(ume_tests PROPERTIES TIMEOUT 120 SKIP_RETURN_CODE 4)

# UME GPU-enabled tests

# Note: UME_SERIAL is defined in the top-level CMakeLists.txt.

add_executable(ume_gpu_tests
  test_array_io.cc
  test_atomic_add.cc
  test_brick.cc
  test_device_mirror.cc
  test_device_mirror_layout.cc
  device_mirror_layout_other.cc
  test_loopback.cc
  test_mem_pool.cc
  test_mesh.cc
  test_partition.cc
  test_scratch_arrays.cc
  custom_main.cc
)

target_link_libraries(ume_gpu_tests PRIVATE
  Ume Catch2::Catch2)

# The same bound as ume_tests'.
catch_discover_tests(ume_gpu_tests PROPERTIES TIMEOUT 120 SKIP_RETURN_CODE 4)

# UME build-configuration tests

# Every translation unit has to agree on UME_SERIAL; check_ume_serial.cmake
# reads the compilation database, which only the Ninja and Makefile generators
# write.
if(CMAKE_EXPORT_COMPILE_COMMANDS AND CMAKE_GENERATOR MATCHES "Ninja|Makefiles")
  add_test(NAME cmake_ume_serial_consistent
    COMMAND ${CMAKE_COMMAND}
      -DCOMPILE_COMMANDS=${CMAKE_BINARY_DIR}/compile_commands.json
      -DUME_SERIAL=${UME_SERIAL}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/check_ume_serial.cmake
    )
endif()

# check_exit_status.cmake tests

# Runs a program through check_exit_status.cmake, which holds it to an exit
# status as well as to its output: the error_stop probes, scale_mesh,
# ume_serial, txt2bin, the read-back tools and ume_mpi below all run so.
set(_exit_status_script ${CMAKE_CURRENT_SOURCE_DIR}/check_exit_status.cmake)
set(_exit_status_check -P ${_exit_status_script})

# A check_exit_status.cmake that accepted everything would leave all of those
# green.  Each refusal runs the script under the script: the outer run
# requires the inner one to exit 1, as cmake -P does on a FATAL_ERROR, and to
# print the sentence of the rule it tests; WILL_FAIL would pass on any
# failure, an unset variable included.  The inner run's options are the
# function's arguments, and an inner ARGS writes its list with \; , which the
# outer run's ARGS hands on as a ; inside one argument.
function(add_exit_status_refusal_test name expect)
  string(REPLACE ";" "$<SEMICOLON>" _inner "${ARGN};-P;${_exit_status_script}")
  add_test(NAME check_exit_status_refuses_${name}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=${CMAKE_COMMAND}
      "-DARGS=${_inner}"
      -DSTATUS=1
      "-DEXPECT=${expect}"
      ${_exit_status_check})
endfunction()
add_exit_status_refusal_test(wrong_status "did not exit 1[\r\n]"
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;echo\;probe output" -DSTATUS=1
  "-DEXPECT=probe output")
# A number is that status exactly, not any failure: cmake -E false exits 1.
add_exit_status_refusal_test(other_nonzero_status "did not exit 2[\r\n]"
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;false" -DSTATUS=2 "-DEXPECT=^$")
add_exit_status_refusal_test(nonzero_given_0
  "did not exit with a nonzero status"
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;echo\;probe output" -DSTATUS=nonzero
  "-DEXPECT=probe output")
add_exit_status_refusal_test(failure_given_0 "did not fail"
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;echo\;probe output" -DSTATUS=failure
  "-DEXPECT=probe output")
add_exit_status_refusal_test(unmatched_expect
  "output does not match \"absent output\""
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;echo\;probe output" -DSTATUS=0
  "-DEXPECT=absent output")
add_exit_status_refusal_test(matched_reject "output matches \"probe\""
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;echo\;probe output" -DSTATUS=0
  "-DEXPECT=probe output" -DREJECT=probe)
# REJECT holds for stderr too: cmake -E cat names a missing file there only.
add_exit_status_refusal_test(matched_reject_on_stderr
  "output matches \"no-such-probe\""
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;cat\;no-such-probe-file" -DSTATUS=1
  "-DEXPECT=no-such-probe-file" -DREJECT=no-such-probe)
add_exit_status_refusal_test(unset_expect "EXPECT is not set"
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;echo\;probe output" -DSTATUS=0)
add_exit_status_refusal_test(unknown_status
  "STATUS \"zero\" is not a number, nonzero or failure"
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;echo\;probe output" -DSTATUS=zero
  "-DEXPECT=probe output")
add_exit_status_refusal_test(malformed_env
  "ENV holds \"UME_CHECK_ENV\", not NAME=VALUE"
  -DPROGRAM=${CMAKE_COMMAND} "-DARGS=-E\;echo\;probe output" -DSTATUS=0
  "-DEXPECT=probe output" -DENV=UME_CHECK_ENV)
# The environment reaches the program, and the launcher goes in front of it:
# cmake -E env sets a variable for the cmake -E environment that follows it.
add_test(NAME check_exit_status_env
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=${CMAKE_COMMAND}
    "-DARGS=-E$<SEMICOLON>environment"
    "-DENV=UME_CHECK_A=a=1$<SEMICOLON>UME_CHECK_B=b"
    -DSTATUS=0
    "-DEXPECT=UME_CHECK_A=a=1[\r\n].*UME_CHECK_B=b[\r\n]|UME_CHECK_B=b[\r\n].*UME_CHECK_A=a=1[\r\n]"
    ${_exit_status_check})
add_test(NAME check_exit_status_launcher
  COMMAND ${CMAKE_COMMAND}
    "-DLAUNCHER=${CMAKE_COMMAND}$<SEMICOLON>-E$<SEMICOLON>env$<SEMICOLON>UME_CHECK_LAUNCHER=in front"
    -DPROGRAM=${CMAKE_COMMAND}
    "-DARGS=-E$<SEMICOLON>environment"
    -DSTATUS=0
    "-DEXPECT=UME_CHECK_LAUNCHER=in front[\r\n]"
    ${_exit_status_check})
# A death by a signal, which only a shell can stage here: nonzero refuses it,
# failure accepts it.
if(UNIX)
  add_exit_status_refusal_test(nonzero_given_signal
    "did not exit with a nonzero status"
    -DPROGRAM=sh "-DARGS=-c\;echo probe output && kill -ABRT $$"
    -DSTATUS=nonzero "-DEXPECT=probe output")
  add_test(NAME check_exit_status_failure_given_signal
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=sh
      "-DARGS=-c$<SEMICOLON>echo probe output && kill -ABRT $$"
      -DSTATUS=failure
      "-DEXPECT=probe output"
      ${_exit_status_check})
endif()

# error_stop tests

# Pool exhaustion has to print its message and exit with a nonzero status.
# The exhaustion leaves claims outstanding and the pool's Finalize asserts that
# none are, so a Debug build dies on that assertion if anything on the error
# path finalizes the pool: error_stop calling finalize() (once before it
# printed, losing the message, then after), or a static destructor that
# std::exit runs.  With a 2 MB pool the same probe's claims fit, and the
# message must not appear.
add_executable(error_stop_probe error_stop_probe.cc)
target_link_libraries(error_stop_probe PRIVATE Ume)
target_compile_definitions(error_stop_probe PRIVATE
  ${COMMON_COMPILE_DEFINITIONS})
set(_error_stop_check
  -DPROGRAM=$<TARGET_FILE:error_stop_probe> ${_exit_status_check})
add_test(NAME error_stop_pool_exhausted
  COMMAND ${CMAKE_COMMAND}
    -DENV=MEMORY_POOL_SIZE_MB=1
    -DSTATUS=nonzero
    "-DEXPECT=Memory pool cannot claim memory\\."
    "-DREJECT=both claims fit"
    ${_error_stop_check})
add_test(NAME error_stop_pool_fits
  COMMAND ${CMAKE_COMMAND}
    -DENV=MEMORY_POOL_SIZE_MB=2
    -DSTATUS=0
    "-DEXPECT=error_stop_probe: both claims fit"
    "-DREJECT=Memory pool cannot claim memory"
    ${_error_stop_check})
set_tests_properties(error_stop_pool_exhausted error_stop_pool_fits
  PROPERTIES TIMEOUT 90)

# Under MPI, error_stop leaves through MPI_Abort, which the standard lets
# return.  The MPI probe defines an MPI_Abort that prints a marker and returns
# MPI_SUCCESS; error_stop must still exit with a failure status, after the
# marker, and never reach the probe's "error_stop returned".  The probe's
# MPI_Abort replaces libmpi's only when libUme is a static archive, so the test
# is registered only for a static Ume.
get_target_property(_ume_type Ume TYPE)
if(USE_MPI AND _ume_type STREQUAL "STATIC_LIBRARY")
  add_executable(error_stop_mpi_probe error_stop_mpi_probe.cc)
  target_link_libraries(error_stop_mpi_probe PRIVATE Ume)
  target_compile_definitions(error_stop_mpi_probe PRIVATE
    ${COMMON_COMPILE_DEFINITIONS})
  add_test(NAME error_stop_mpi_abort_returns
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:error_stop_mpi_probe>
      -DSTATUS=nonzero
      "-DEXPECT=error_stop_mpi_probe: stopping\\..*error_stop_mpi_probe: MPI_Abort called; it returns"
      "-DREJECT=error_stop returned"
      ${_exit_status_check})
  set_tests_properties(error_stop_mpi_abort_returns PROPERTIES TIMEOUT 90)
endif()

# Driver test meshes

# Writes a one-partition mesh holding only zones with the given masks; the
# scale_mesh and ume_mpi driver tests below read it.
add_executable(write_zone_mask_mesh write_zone_mask_mesh.cc)
target_link_libraries(write_zone_mask_mesh PRIVATE Ume)
target_compile_definitions(write_zone_mask_mesh PRIVATE
  ${COMMON_COMPILE_DEFINITIONS})

# scale_mesh driver tests

# Each failure below has to exit 1 as well as say why, and each success and
# each read-back of its output has to exit 0 as well as print what it should,
# so each runs through check_exit_status.cmake: under a pass expression ctest
# ignores the exit status, and a scale_mesh that printed the message and exited
# 0, or printed "Done." and exited 1, passed.  The three
# scale_mesh_stitch_<name> runs of add_scale_mesh_stitch_test are the
# exception: nothing checks what they print, only the mesh they write, so they
# set no pass expression and ctest holds them to exit 0 itself.

# A basename with no partition file behind it has to stop scale_mesh before it
# reads the unopened stream as a mesh.  "Aborting." is printed only on the
# failure path; an unchecked open went on to Mesh::read, which in a Debug
# build stops at an assertion instead.
add_test(NAME scale_mesh_unreadable_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:scale_mesh>
    "-DARGS=${CMAKE_CURRENT_BINARY_DIR}/no-such-mesh$<SEMICOLON>2"
    -DSTATUS=1
    "-DEXPECT=Unable to open file \"[^\"]*/no-such-mesh\\.00000\\.ume\" for reading\\.[\r\n]+Aborting\\."
    ${_exit_status_check})
set_tests_properties(scale_mesh_unreadable_mesh PROPERTIES TIMEOUT 90)

# An output file that cannot be opened has to fail the run too: an unchecked
# open wrote nothing, printed "Done." and exited 0.  A directory sits where
# scale 1 writes its partition file.
set(_scale_mesh_dir ${CMAKE_CURRENT_BINARY_DIR}/scale_mesh_meshes)
file(MAKE_DIRECTORY ${_scale_mesh_dir}/unwritable.00001.00000.ume)
add_test(NAME scale_mesh_write_input_mesh
  COMMAND write_zone_mask_mesh ${_scale_mesh_dir}/unwritable.00000.ume 1)
set_tests_properties(scale_mesh_write_input_mesh PROPERTIES
  FIXTURES_SETUP scale_mesh_input_mesh)
add_test(NAME scale_mesh_unwritable_output
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:scale_mesh>
    "-DARGS=${_scale_mesh_dir}/unwritable$<SEMICOLON>1"
    -DSTATUS=1
    "-DEXPECT=Unable to open file \"[^\"]*/unwritable\\.00001\\.00000\\.ume\" for writing\\.[\r\n]+Aborting\\."
    ${_exit_status_check})
set_tests_properties(scale_mesh_unwritable_output PROPERTIES
  FIXTURES_REQUIRED scale_mesh_input_mesh
  TIMEOUT 90)

# A partition file that ends early has to fail the run too: Mesh::read goes
# quiet once its stream fails, and scale_mesh scaled and wrote what it had and
# printed "Done.".  Ten bytes off the end take the zones' subset count and the
# newlines after it; ume_serial_truncated_midway_mesh cuts ahead of later tags.
# The same mesh written whole reaches "Done.", the control.
add_test(NAME scale_mesh_write_truncated_mesh
  COMMAND write_zone_mask_mesh --drop-last=10
    ${_scale_mesh_dir}/truncated.00000.ume 1 1 -1 -1)
add_test(NAME scale_mesh_write_intact_mesh
  COMMAND write_zone_mask_mesh ${_scale_mesh_dir}/intact.00000.ume 1 1 -1 -1)
set_tests_properties(scale_mesh_write_truncated_mesh PROPERTIES
  FIXTURES_SETUP scale_mesh_truncated_input)
set_tests_properties(scale_mesh_write_intact_mesh PROPERTIES
  FIXTURES_SETUP scale_mesh_intact_input)
add_test(NAME scale_mesh_truncated_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:scale_mesh>
    "-DARGS=${_scale_mesh_dir}/truncated$<SEMICOLON>1"
    -DSTATUS=1
    "-DEXPECT=Unable to read a mesh from file \"[^\"]*/truncated\\.00000\\.ume\"\\.[\r\n]+Aborting\\."
    ${_exit_status_check})
set_tests_properties(scale_mesh_truncated_mesh PROPERTIES
  FIXTURES_REQUIRED scale_mesh_truncated_input
  TIMEOUT 90)
add_test(NAME scale_mesh_intact_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:scale_mesh>
    "-DARGS=${_scale_mesh_dir}/intact$<SEMICOLON>1"
    -DSTATUS=0
    "-DEXPECT=Done\\."
    "-DREJECT=Aborting\\."
    ${_exit_status_check})
set_tests_properties(scale_mesh_intact_mesh PROPERTIES
  FIXTURES_REQUIRED scale_mesh_intact_input
  TIMEOUT 90)

# An output file that opens but cannot be written, as on a full disk, has to
# fail the run as well: an unchecked write left an empty file, printed "Done."
# and exited 0.  A file-size limit of zero stands in for the full disk, with
# SIGXFSZ ignored so that the write fails with EFBIG instead of killing the
# process; the limit does not apply to the read.  scale_mesh_intact_mesh, the
# same mesh with no limit, is the control.  Registered only without MPI: an MPI
# build's scale_mesh starts as an OpenMPI singleton, and on Linux its PMIx
# startup cannot create its shared-memory segment under the zero limit
# (PMIX_ERR_OUT_OF_RESOURCE), so MPI_Init aborts before the write is tried.
# write_mesh's stream check has no MPI branch, and the non-MPI builds run it.
# The check runs sh, which sets both and execs scale_mesh: set on the cmake that
# runs the check instead, the limit would reach scale_mesh but the ignored
# SIGXFSZ would not, since execute_process resets the child's signals.
if(UNIX AND NOT USE_MPI)
  add_test(NAME scale_mesh_write_size_limited_mesh
    COMMAND write_zone_mask_mesh
      ${_scale_mesh_dir}/size_limited.00000.ume 1 1 -1 -1)
  set_tests_properties(scale_mesh_write_size_limited_mesh PROPERTIES
    FIXTURES_SETUP scale_mesh_size_limited_input)
  set(_scale_mesh_size_limited_args
    -c "trap '' XFSZ && ulimit -f 0 && exec \"$0\" \"$@\""
    $<TARGET_FILE:scale_mesh> ${_scale_mesh_dir}/size_limited 1)
  list(JOIN _scale_mesh_size_limited_args "$<SEMICOLON>"
    _scale_mesh_size_limited_args)
  add_test(NAME scale_mesh_output_over_size_limit
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=sh
      "-DARGS=${_scale_mesh_size_limited_args}"
      -DSTATUS=1
      "-DEXPECT=Unable to write a mesh to file \"[^\"]*/size_limited\\.00001\\.00000\\.ume\"\\.[\r\n]+Aborting\\."
      ${_exit_status_check})
  set_tests_properties(scale_mesh_output_over_size_limit PROPERTIES
    FIXTURES_REQUIRED scale_mesh_size_limited_input
    TIMEOUT 90)
endif()

# Writes a one-partition mesh of points, or prints the points of one; the
# stitch tests below use it on both sides of scale_mesh.
add_executable(point_mesh point_mesh.cc)
target_link_libraries(point_mesh PRIVATE Ume)
target_compile_definitions(point_mesh PRIVATE ${COMMON_COMPILE_DEFINITIONS})

# Scale 2 stitches one copy of the mesh to its +x side, translated by the
# mesh's x extent.  The extent was taken as the largest x, which is right
# only when the smallest is 0: on [-1, 0] the copy landed on its original, and
# on [1, 3] it left a gap of 1.  Each test writes the mesh on the given
# coordinates, scales it, and matches every point of the result.  A copy
# keeps its original's y and z: scale_mesh once set only the stitched
# component of a copied point and left the other two at whatever the resize
# put there, which a mesh with every point at y = z = 0 could not show and
# the off_axis mesh does.  The file the read-back reads is removed before the
# stitch runs: left from an earlier run, it let the read-back pass on a
# scale_mesh that wrote its output under another name.
function(add_scale_mesh_stitch_test name expected)
  set(_basename ${_scale_mesh_dir}/${name})
  set(_output ${_basename}.00002.00000.ume)
  add_test(NAME scale_mesh_write_${name}_mesh
    COMMAND point_mesh write ${_basename}.00000.ume ${ARGN})
  add_test(NAME scale_mesh_remove_${name}_output
    COMMAND ${CMAKE_COMMAND} -E rm -f ${_output})
  set_tests_properties(
    scale_mesh_write_${name}_mesh scale_mesh_remove_${name}_output PROPERTIES
    FIXTURES_SETUP scale_mesh_${name}_input)
  add_test(NAME scale_mesh_stitch_${name}
    COMMAND scale_mesh ${_basename} 2)
  set_tests_properties(scale_mesh_stitch_${name} PROPERTIES
    FIXTURES_REQUIRED scale_mesh_${name}_input
    FIXTURES_SETUP scale_mesh_${name}_output
    TIMEOUT 90)
  add_test(NAME scale_mesh_stitched_${name}_points
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:point_mesh>
      "-DARGS=print$<SEMICOLON>${_output}"
      # These helpers initialize Kokkos, which warns about an unset
      # OMP_PROC_BIND on stdout; the expected output is anchored, so keep it
      # quiet.
      -DENV=OMP_PROC_BIND=false
      -DSTATUS=0
      "-DEXPECT=^${expected}$"
      ${_exit_status_check})
  set_tests_properties(scale_mesh_stitched_${name}_points PROPERTIES
    FIXTURES_REQUIRED scale_mesh_${name}_output)
endfunction()

set(_p "[\r\n]+point")
add_scale_mesh_stitch_test(negative
  "point 0: -1 0 0${_p} 1: 0 0 0${_p} 2: 0 0 0${_p} 3: 1 0 0[\r\n]*"
  -1 0)
add_scale_mesh_stitch_test(positive
  "point 0: 1 0 0${_p} 1: 3 0 0${_p} 2: 3 0 0${_p} 3: 5 0 0[\r\n]*"
  1 3)
add_scale_mesh_stitch_test(off_axis
  "point 0: 0 1 2${_p} 1: 1 -3 0.5${_p} 2: 1 1 2${_p} 3: 2 -3 0.5[\r\n]*"
  0,1,2 1,-3,0.5)

# Writes a one-partition mesh with every entity, or prints the entity data of
# one; the tests below use it on both sides of scale_mesh.
add_executable(entity_mesh entity_mesh.cc)
target_link_libraries(entity_mesh PRIVATE Ume)
target_compile_definitions(entity_mesh PRIVATE ${COMMON_COMPILE_DEFINITIONS})

# The stitched copy of each entity has to carry its original's mask,
# communication type and subsets, and its index maps have to keep the -1
# sentinels.  scale_mesh copied only the index maps and the coordinates: the
# copied half had mask 0, which every kernel skips, and no subsets, and the
# offset turned each sentinel into the original's last entity: a boundary
# face's missing second zone, `m:f>z2 == -1`, became a zone of the original.
# The view-backed (INTA_T) maps had their own copy of that offset, without the
# sentinel check, which the -1 in `m:c>z` shows.  The expected lines are entity_mesh's mesh doubled along x by hand.  The
# output is removed before the stitch, as for the point meshes above.
set(_entity_lines
  "points lsize 4 size 4"
  "points mask: 1 -1 1 -1"
  "points comm_type: 1 2 1 2"
  "points subset corner lsize 2 elements: 1 3 mask: 3 3"
  "edges lsize 2 size 2"
  "edges mask: 1 1"
  "edges comm_type: 1 1"
  "faces lsize 6 size 6"
  "faces mask: 1 -1 1 1 -1 1"
  "faces comm_type: 1 2 3 1 2 3"
  "faces subset boundary lsize 4 elements: 1 2 4 5 mask: -1 -2 -1 -2"
  "sides lsize 4 size 4"
  "sides mask: 1 -1 1 -1"
  "sides comm_type: 1 2 1 2"
  "corners lsize 4 size 4"
  "corners mask: 1 -1 1 -1"
  "corners comm_type: 1 2 1 2"
  "zones lsize 4 size 4"
  "zones mask: 1 -1 1 -1"
  "zones comm_type: 1 2 1 2"
  "zones subset inner lsize 2 elements: 0 2 mask: 1 1"
  "zones subset all lsize 4 elements: 0 1 2 3 mask: 1 -1 1 -1"
  "iotas lsize 2 size 2"
  "iotas mask: 1 1"
  "iotas comm_type: 1 1"
  "m:e>p1: 0 2"
  "m:e>p2: 1 3"
  "m:f>z1: 0 0 1 2 2 3"
  "m:f>z2: 1 -1 -1 3 -1 -1"
  "m:s>z: 0 1 2 3"
  "m:s>p1: 0 1 2 3"
  "m:s>p2: 1 0 3 2"
  "m:s>e: 0 0 1 1"
  "m:s>f: 0 2 3 5"
  "m:s>c1: 0 1 2 3"
  "m:s>c2: 1 0 3 2"
  "m:s>s2: 1 0 3 2"
  "m:s>s3: 0 1 2 3"
  "m:s>s4: 1 0 3 2"
  "m:s>s5: 1 -1 3 -1"
  "m:c>p: 0 1 2 3"
  "m:c>z: 0 -1 2 -1"
  "m:a>z: 1 3"
  "m:a>f: 2 5"
  "m:a>p: 1 3"
  "m:a>e: 0 1"
  "m:a>s: 1 3")
string(JOIN "[\r\n]+" _entity_expected ${_entity_lines})
set(_entity_output ${_scale_mesh_dir}/entities.00002.00000.ume)
add_test(NAME scale_mesh_write_entity_mesh
  COMMAND entity_mesh write ${_scale_mesh_dir}/entities.00000.ume)
add_test(NAME scale_mesh_remove_entity_output
  COMMAND ${CMAKE_COMMAND} -E rm -f ${_entity_output})
set_tests_properties(
  scale_mesh_write_entity_mesh scale_mesh_remove_entity_output PROPERTIES
  FIXTURES_SETUP scale_mesh_entity_input)
add_test(NAME scale_mesh_stitch_entities
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:scale_mesh>
    "-DARGS=${_scale_mesh_dir}/entities$<SEMICOLON>2"
    -DSTATUS=0
    "-DEXPECT=Done\\."
    "-DREJECT=Aborting\\."
    ${_exit_status_check})
set_tests_properties(scale_mesh_stitch_entities PROPERTIES
  FIXTURES_REQUIRED scale_mesh_entity_input
  FIXTURES_SETUP scale_mesh_entity_output
  TIMEOUT 90)
add_test(NAME scale_mesh_stitched_entities
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:entity_mesh>
    "-DARGS=print$<SEMICOLON>${_entity_output}"
    # entity_mesh initializes Kokkos, which warns about an unset OMP_PROC_BIND
    # on stdout; the expected output is anchored, so keep it quiet.
    -DENV=OMP_PROC_BIND=false
    -DSTATUS=0
    "-DEXPECT=^${_entity_expected}[\r\n]*$"
    ${_exit_status_check})
set_tests_properties(scale_mesh_stitched_entities PROPERTIES
  FIXTURES_REQUIRED scale_mesh_entity_output)

# scale_mesh stitches a single-rank mesh without ghosts and has to refuse any
# other: a partition of a larger mesh, or a mesh with ghosts, whose copies
# would land among the local entities.  It went on and wrote a mesh whose
# copied half had no exchange lists.  scale_mesh_stitch_entities, the same
# mesh with one rank and no ghosts, is the control.
foreach(_refused IN ITEMS numpe ghost)
  if(_refused STREQUAL "numpe")
    set(_flag --numpe=2)
    set(_message "scale_mesh needs a single-rank mesh\\; this is rank 0 of 2")
  else()
    set(_flag --ghost-zone)
    set(_message "scale_mesh needs a mesh without ghosts\\; its zones \\[2, 3\\) are ghosts")
  endif()
  add_test(NAME scale_mesh_write_${_refused}_mesh
    COMMAND entity_mesh write ${_scale_mesh_dir}/${_refused}.00000.ume ${_flag})
  set_tests_properties(scale_mesh_write_${_refused}_mesh PROPERTIES
    FIXTURES_SETUP scale_mesh_${_refused}_input)
  add_test(NAME scale_mesh_refuses_${_refused}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:scale_mesh>
      "-DARGS=${_scale_mesh_dir}/${_refused}$<SEMICOLON>2"
      -DSTATUS=1
      "-DEXPECT=${_message}\\.[\r\n]+Aborting\\."
      "-DREJECT=Done\\."
      ${_exit_status_check})
  set_tests_properties(scale_mesh_refuses_${_refused} PROPERTIES
    FIXTURES_REQUIRED scale_mesh_${_refused}_input
    TIMEOUT 90)
endforeach()

# The scale factor has to be a whole positive power of 2.  atoi read "1x" as
# 1 and scaled by it; it read the most negative int as itself, which the
# power-of-2 test `scale & (scale - 1)` passed (by signed overflow), and the
# run wrote an unscaled mesh under a negative scale.  scale_mesh checks the
# scale before it reads the mesh, so these need none written.
# scale_mesh_intact_mesh, scale 1 on the same basename, is the control.
foreach(_bad_scale IN ITEMS 1x -2147483648)
  add_test(NAME scale_mesh_bad_scale_${_bad_scale}
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:scale_mesh>
      "-DARGS=${_scale_mesh_dir}/intact$<SEMICOLON>${_bad_scale}"
      -DSTATUS=1
      "-DEXPECT=Scale must be a power of 2, got \"${_bad_scale}\""
      "-DREJECT=Done\\."
      ${_exit_status_check})
  set_tests_properties(scale_mesh_bad_scale_${_bad_scale} PROPERTIES
    TIMEOUT 90)
endforeach()

# The scale factor has to be checked before the mesh is read, as ume_mpi
# checks its arguments: scale_mesh read the whole mesh first, so a bad scale
# was reported only after a read that can take minutes, and not at all when
# the read failed.  The basename is scale_mesh_unreadable_mesh's, which with
# scale 2 is the control: the same missing file reported as "Unable to open".
add_test(NAME scale_mesh_bad_scale_before_read
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:scale_mesh>
    "-DARGS=${CMAKE_CURRENT_BINARY_DIR}/no-such-mesh$<SEMICOLON>3"
    -DSTATUS=1
    "-DEXPECT=Scale must be a power of 2, got \"3\""
    "-DREJECT=Unable to open"
    ${_exit_status_check})
set_tests_properties(scale_mesh_bad_scale_before_read PROPERTIES TIMEOUT 90)

# ume_serial driver tests

# Every failure ume_serial reports has to be its exit status as well: a
# command line that names no mesh, one that names none once the --kokkos-*
# arguments are stripped, and a file that cannot be opened.
add_test(NAME ume_serial_no_arguments
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_serial>
    -DSTATUS=1
    "-DEXPECT=Usage: ume_serial "
    ${_exit_status_check})
add_test(NAME ume_serial_only_kokkos_args
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_serial>
    -DARGS=--kokkos-num-threads=1
    -DSTATUS=1
    "-DEXPECT=Usage: ume_serial "
    ${_exit_status_check})
add_test(NAME ume_serial_unopenable_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_serial>
    -DARGS=${CMAKE_CURRENT_BINARY_DIR}/no-such-mesh.ume
    -DSTATUS=1
    "-DEXPECT=Unable to open file \"[^\"]*/no-such-mesh\\.ume\" for reading\\."
    ${_exit_status_check})
set_tests_properties(
  ume_serial_no_arguments ume_serial_only_kokkos_args
  ume_serial_unopenable_mesh PROPERTIES TIMEOUT 90)

# A rank file that ends early has to fail the run as one that cannot be
# opened does: ume_serial checked only the open, read the file as far as it
# went and computed on it, and exited 0.  The cut is scale_mesh_truncated_mesh's.
# The same mesh whole exits 0, the control.
set(_ume_serial_dir ${CMAKE_CURRENT_BINARY_DIR}/ume_serial_meshes)
file(MAKE_DIRECTORY ${_ume_serial_dir})
add_test(NAME ume_serial_write_truncated_mesh
  COMMAND write_zone_mask_mesh --drop-last=10
    ${_ume_serial_dir}/truncated.00000.ume 1 1 -1 -1)
add_test(NAME ume_serial_write_intact_mesh
  COMMAND write_zone_mask_mesh ${_ume_serial_dir}/intact.00000.ume 1 1 -1 -1)
# The same mesh cut in half, 502 of its 1004 bytes off the end: the file ends
# inside the length word of the sides' cpy_idx, ahead of the sides' neighbor
# tags and the corners' and zones' tags.  Each of those was asserted on even
# once the stream had failed, so a Debug build died on SIGABRT before the read
# could be reported.
add_test(NAME ume_serial_write_truncated_midway_mesh
  COMMAND write_zone_mask_mesh --drop-last=502
    ${_ume_serial_dir}/truncated-midway.00000.ume 1 1 -1 -1)
set_tests_properties(
  ume_serial_write_truncated_mesh ume_serial_write_intact_mesh
  ume_serial_write_truncated_midway_mesh PROPERTIES
  FIXTURES_SETUP ume_serial_meshes)
add_test(NAME ume_serial_truncated_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_serial>
    -DARGS=${_ume_serial_dir}/truncated.00000.ume
    -DSTATUS=1
    "-DEXPECT=Unable to read a mesh from file \"[^\"]*/truncated\\.00000\\.ume\"\\."
    ${_exit_status_check})
add_test(NAME ume_serial_intact_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_serial>
    -DARGS=${_ume_serial_dir}/intact.00000.ume
    -DSTATUS=0
    "-DEXPECT=Reading: [^\r\n]*/intact\\.00000\\.ume"
    "-DREJECT=Unable to"
    ${_exit_status_check})
add_test(NAME ume_serial_truncated_midway_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_serial>
    -DARGS=${_ume_serial_dir}/truncated-midway.00000.ume
    -DSTATUS=1
    "-DEXPECT=Unable to read a mesh from file \"[^\"]*/truncated-midway\\.00000\\.ume\"\\."
    ${_exit_status_check})
set_tests_properties(ume_serial_truncated_mesh ume_serial_intact_mesh
  ume_serial_truncated_midway_mesh
  PROPERTIES
  FIXTURES_REQUIRED ume_serial_meshes
  TIMEOUT 90)
# A complete set whose rank 1 has one point coordinate for two points.  The
# audit of rank 1 says so, and the cross-rank check, which would only say it
# again, is skipped rather than run on it.
add_test(NAME ume_serial_write_malformed_rank_0
  COMMAND write_zone_mask_mesh --interior-points=2 --mype=0 --numpe=2
    ${_ume_serial_dir}/malformed.00000.ume 1)
add_test(NAME ume_serial_write_malformed_rank_1
  COMMAND write_zone_mask_mesh --interior-points=2 --mype=1 --numpe=2
    --pcoord-length=1 ${_ume_serial_dir}/malformed.00001.ume 1)
set_tests_properties(
  ume_serial_write_malformed_rank_0 ume_serial_write_malformed_rank_1
  PROPERTIES FIXTURES_SETUP ume_serial_malformed_set)
add_test(NAME ume_serial_malformed_rank
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_serial>
    "-DARGS=--audit$<SEMICOLON>${_ume_serial_dir}/malformed.00000.ume$<SEMICOLON>${_ume_serial_dir}/malformed.00001.ume"
    -DSTATUS=1
    "-DEXPECT=Audit of rank 1\n  \\[array lengths\\] pcoord has 1 entries for 2 points\n.*Cross-rank check skipped: rank 1 has arrays of the wrong length"
    "-DREJECT=Cross-rank check\n"
    ${_exit_status_check})
set_tests_properties(ume_serial_malformed_rank PROPERTIES
  FIXTURES_REQUIRED ume_serial_malformed_set TIMEOUT 90)
# A file that is not a mesh at all: its text read as a length asks for more
# memory than there is, and the exception has to end in a message and exit 1.
# AddressSanitizer aborts on that allocation instead of throwing.
set(_not_a_mesh ${CMAKE_CURRENT_SOURCE_DIR}/txt2bin_point_mesh.txt)
if(NOT UME_SANITIZE)
  add_test(NAME ume_serial_not_a_mesh
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:ume_serial>
      -DARGS=${_not_a_mesh}
      -DSTATUS=1
      "-DEXPECT=ume_serial: "
      ${_exit_status_check})
  set_tests_properties(ume_serial_not_a_mesh PROPERTIES TIMEOUT 90)
endif()

# txt2bin driver tests

# txt2bin_point_mesh.txt is a one-point mesh in the text format.  A binary
# file that opens but cannot be written has to fail the conversion: an
# unchecked write left an empty file, which the verification read then took
# for a mesh (and a Debug build stopped at an assertion in it).
# txt2bin_output_on_full_disk converts to /dev/full, which opens and then
# fails every write with ENOSPC, as a full disk does.  It used to set a zero
# file-size limit instead, as scale_mesh_output_over_size_limit does, but a
# limit applies to the whole process: on an MI300A (ROCm 6.4.2) a file the
# HIP runtime writes during Kokkos' start-up fell under it too, and the run
# died with "LLVM ERROR: IO failure on output stream: File too large" instead
# of reporting the failed write.  Without the check after the write, the run
# exits 2 instead, from the verification read of /dev/full's zeros.
# txt2bin_point_mesh, the same conversion to a regular file, is the control.
set(_txt2bin_dir ${CMAKE_CURRENT_BINARY_DIR}/txt2bin_meshes)
file(MAKE_DIRECTORY ${_txt2bin_dir})
set(_txt2bin_input ${CMAKE_CURRENT_SOURCE_DIR}/txt2bin_point_mesh.txt)
add_test(NAME txt2bin_point_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:txt2bin>
    "-DARGS=${_txt2bin_input}$<SEMICOLON>${_txt2bin_dir}/point.ume"
    -DSTATUS=0
    "-DEXPECT=Copy verified"
    "-DREJECT=Unable to"
    ${_exit_status_check})
set_tests_properties(txt2bin_point_mesh PROPERTIES TIMEOUT 90)

# Two damaged copies of the same mesh, which txt2bin has to reject with a
# message naming what it found.  truncated.txt stops after the second tag: the
# tag reader took the trailing ':' and ' ' off an empty tag with back(), which
# a Debug build stopped at as an assertion.  long_line.txt has a "Ghost Points"
# header line 300 characters too long: the line reader read into a 256-byte
# buffer, so its message showed the first 255 and lost the rest, here "END".
# txt2bin_point_mesh, the undamaged file, is the control for both.
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
  ${_txt2bin_input})
file(STRINGS ${_txt2bin_input} _txt2bin_head LIMIT_COUNT 2)
list(JOIN _txt2bin_head "\n" _txt2bin_head)
file(WRITE ${_txt2bin_dir}/truncated.txt "${_txt2bin_head}\n")
file(READ ${_txt2bin_input} _txt2bin_text)
string(REPEAT "0" 300 _txt2bin_pad)
string(REPLACE "\nGhost Points\n" "\nGhost Points${_txt2bin_pad}END\n"
  _txt2bin_long "${_txt2bin_text}")
file(WRITE ${_txt2bin_dir}/long_line.txt "${_txt2bin_long}")
add_test(NAME txt2bin_truncated_input
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:txt2bin>
    "-DARGS=${_txt2bin_dir}/truncated.txt$<SEMICOLON>${_txt2bin_dir}/truncated.ume"
    -DSTATUS=1
    "-DEXPECT=Expecting tag \"This rank\", got \"\""
    ${_exit_status_check})
add_test(NAME txt2bin_long_line
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:txt2bin>
    "-DARGS=${_txt2bin_dir}/long_line.txt$<SEMICOLON>${_txt2bin_dir}/long_line.ume"
    -DSTATUS=1
    "-DEXPECT=Expecting line \"Ghost Points\", got \"Ghost Points0+END"
    ${_exit_status_check})
set_tests_properties(txt2bin_truncated_input txt2bin_long_line
  PROPERTIES TIMEOUT 90)
if(EXISTS /dev/full)
  add_test(NAME txt2bin_output_on_full_disk
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:txt2bin>
      "-DARGS=${_txt2bin_input}$<SEMICOLON>/dev/full"
      -DSTATUS=4
      "-DEXPECT=Unable to write a mesh to file \"/dev/full\"\\."
      ${_exit_status_check})
  set_tests_properties(txt2bin_output_on_full_disk PROPERTIES TIMEOUT 90)
endif()

# UME driver startup tests

# ume_mpi run as an MPI singleton.  A command-line error -- a missing
# basename, or one that the --kokkos-* argument stripping leaves missing --
# fails identically on every rank, so ume_mpi returns through its teardown,
# and the usage synopsis is what the test looks for.  A partition file that
# cannot be read is one rank's failure and has to end in Comm::MPI::abort:
# one rank cannot show the others being taken down rather than left in a
# gathscat, so the abort message is what tells abort() from a return.
if(TARGET ume_mpi)
  set(_ume_mpi_check -DPROGRAM=$<TARGET_FILE:ume_mpi> ${_exit_status_check})
  add_test(NAME ume_mpi_no_basename
    COMMAND ${CMAKE_COMMAND}
      -DSTATUS=1
      "-DEXPECT=no mesh basename was given.*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check})
  add_test(NAME ume_mpi_only_kokkos_args
    COMMAND ${CMAKE_COMMAND}
      -DARGS=--kokkos-num-threads=1
      -DSTATUS=1
      "-DEXPECT=no mesh basename was given.*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check})
  add_test(NAME ume_mpi_unreadable_mesh
    COMMAND ${CMAKE_COMMAND}
      -DARGS=${CMAKE_CURRENT_BINARY_DIR}/no-such-mesh
      -DSTATUS=failure
      "-DEXPECT=Transport::abort: this rank could not read its mesh file"
      ${_ume_mpi_check})
  set_tests_properties(
    ume_mpi_no_basename ume_mpi_only_kokkos_args ume_mpi_unreadable_mesh
    PROPERTIES TIMEOUT 90)

  # Without --compare, ume_mpi seeds its gradient in one interior zone
  # (mask >= 1) of each rank.  Searching upward from the middle of the zone
  # range ran off the end when the upper half held none; a rank with no
  # interior zone at all, which an over-decomposed mesh has, has to take the
  # job down.
  set(_zone_mask_dir ${CMAKE_CURRENT_BINARY_DIR}/zone_mask_meshes)
  file(MAKE_DIRECTORY ${_zone_mask_dir})
  # ume_mpi_long_basename names its mesh by an absolute basename more than
  # 112 characters long, whatever the length of the build directory's path:
  # read_mesh() once formatted the file name into a char[80].
  string(REPEAT "/long-basename" 8 _long_subdir)
  set(_long_basename_dir ${_zone_mask_dir}${_long_subdir})
  file(MAKE_DIRECTORY ${_long_basename_dir})
  add_test(NAME ume_mpi_write_no_zone_mesh
    COMMAND write_zone_mask_mesh no-zones.00000.ume
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_write_lower_interior_mesh
    COMMAND write_zone_mask_mesh lower-interior.00000.ume 1 1 -1 -1
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_write_long_basename_mesh
    COMMAND write_zone_mask_mesh
      ${_long_basename_dir}/lower-interior.00000.ume 1 1 -1 -1)
  # The lower-interior mesh cut short as in scale_mesh_truncated_mesh above.
  add_test(NAME ume_mpi_write_truncated_mesh
    COMMAND write_zone_mask_mesh --drop-last=10
      truncated.00000.ume 1 1 -1 -1
    WORKING_DIRECTORY ${_zone_mask_dir})
  # The lower-interior mesh with two interior points that no corner touches:
  # both point gradients divide zero by a zero volume there, so both are NaN.
  add_test(NAME ume_mpi_write_nan_gradient_mesh
    COMMAND write_zone_mask_mesh --interior-points=2
      nan-gradient.00000.ume 1 1 -1 -1
    WORKING_DIRECTORY ${_zone_mask_dir})
  set_tests_properties(
    ume_mpi_write_no_zone_mesh ume_mpi_write_lower_interior_mesh
    ume_mpi_write_long_basename_mesh ume_mpi_write_truncated_mesh
    ume_mpi_write_nan_gradient_mesh PROPERTIES
    FIXTURES_SETUP ume_mpi_zone_mask_meshes)

  add_test(NAME ume_mpi_no_interior_zone
    COMMAND ${CMAKE_COMMAND}
      -DARGS=no-zones
      -DSTATUS=failure
      "-DEXPECT=Transport::abort: this rank holds no interior zones, and a spike run without --compare seeds one on every rank"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  # Also the control for ume_mpi_nan_gradient_reported below: its gradients
  # are finite and equal, so the compare has nothing to report.
  add_test(NAME ume_mpi_interior_zones_in_lower_half
    COMMAND ${CMAKE_COMMAND}
      -DARGS=lower-interior
      -DSTATUS=0
      "-DEXPECT=Checking gradient result.*Done\\."
      "-DREJECT=[pz]grad != [pz]grad_invert"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  # A gradient that is NaN has to be reported as a mismatch, and a mismatch
  # has to fail the run.  The compare tested `difference > tol`, which is false
  # for a NaN, and printed nothing for the one result it most needed to show;
  # and a mismatch, NaN or not, was only printed, with ume_mpi exiting 0.  The
  # run still has to reach "Done.": the failure waits for the end.  "-nan" as
  # well as "nan", since x86-64 prints 0.0/0.0 with its sign bit set.
  set(_nan_vec3 "<-?nan, -?nan, -?nan>")
  add_test(NAME ume_mpi_nan_gradient_reported
    COMMAND ${CMAKE_COMMAND}
      -DARGS=nan-gradient
      -DSTATUS=1
      "-DEXPECT=PE0 pgrad != pgrad_invert P0 1: ${_nan_vec3} vs\\. ${_nan_vec3}.*Done\\..*ume_mpi: a result check failed on at least one rank"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_long_basename
    COMMAND ${CMAKE_COMMAND}
      -DARGS=${_long_basename_dir}/lower-interior
      -DSTATUS=0
      "-DEXPECT=Checking gradient result.*Done\\."
      ${_ume_mpi_check})
  # A partition file that ends early has to take the job down as one that
  # cannot be opened does; unchecked, the rank ran on whatever Mesh::read had
  # reached.  ume_mpi_interior_zones_in_lower_half, on the same mesh whole, is
  # the control.
  add_test(NAME ume_mpi_truncated_mesh
    COMMAND ${CMAKE_COMMAND}
      -DARGS=truncated
      -DSTATUS=failure
      "-DEXPECT=Unable to read a mesh from file \"truncated\\.00000\\.ume\"\\..*Transport::abort: this rank could not read its mesh file"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  # The count after -i has to be a non-negative integer.  atoi read "-1" as -1,
  # which became SIZE_MAX iterations of every timed loop, and "2x" as 2; both
  # have to take the job down instead.  A plain "2" runs to the end, the
  # control.
  add_test(NAME ume_mpi_negative_iteration_count
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>-i$<SEMICOLON>-1"
      -DSTATUS=1
      "-DEXPECT=iteration count after -i .*got \"-1\".*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_trailing_garbage_iteration_count
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>-i$<SEMICOLON>2x"
      -DSTATUS=1
      "-DEXPECT=iteration count after -i .*got \"2x\".*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_iteration_count
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>-i$<SEMICOLON>2"
      -DSTATUS=0
      "-DEXPECT=Checking gradient result.*Done\\."
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  # An -i with no count, an option ume_mpi does not know, and a second
  # positional argument each have to fail with the usage synopsis rather than
  # run: the first two once ran with one iteration and the third was ignored,
  # all exiting 0.
  # ume_mpi_iteration_count above is the control.
  add_test(NAME ume_mpi_missing_iteration_count
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>-i"
      -DSTATUS=1
      "-DEXPECT=-i needs an iteration count.*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_unknown_argument
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>-n$<SEMICOLON>2"
      -DSTATUS=1
      "-DEXPECT=unknown option \"-n\".*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_unknown_field
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>--field$<SEMICOLON>bogus"
      -DSTATUS=1
      "-DEXPECT=field after --field is spike or quadratic, got \"bogus\".*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_missing_field
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>--field"
      -DSTATUS=1
      "-DEXPECT=--field needs spike or quadratic.*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  # The quadratic field seeds no zone, so a rank without an interior zone
  # runs; ume_mpi_no_interior_zone, on the same mesh, is the control.
  add_test(NAME ume_mpi_quadratic_no_interior_zone
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=no-zones$<SEMICOLON>--field$<SEMICOLON>quadratic"
      -DSTATUS=0
      "-DEXPECT=Checking gradient result.*Done\\."
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  # Under --compare only the rank holding the reference's zone seeds it, so
  # a rank with no interior zone runs; a zone held by no rank fails the
  # comparison, which would otherwise pass on no zones at all.  A spike
  # reference from the lower-interior mesh, which holds the zone, is the
  # control.  --dump-grad seeds on its one rank, and that rank needs an
  # interior zone.  The side-cars say what the masks' meshes call their zones.
  set(_empty_kinds "edge 0 0\nface 0 0\n")
  set(_no_zone_kinds "corner 0 0\nside 0 0\niota 0 0\n")
  file(WRITE ${_zone_mask_dir}/no-zones.00000.gid
    "ume_gid 1\nmype 0\nnumpe 1\npoint 0 0\n${_empty_kinds}zone 0 0\n"
    "${_no_zone_kinds}")
  file(WRITE ${_zone_mask_dir}/lower-interior.00000.gid
    "ume_gid 1\nmype 0\nnumpe 1\npoint 0 0\n${_empty_kinds}zone 4 0\n"
    "0 1 2 3\n${_no_zone_kinds}")
  add_test(NAME ume_mpi_spike_reference
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>--dump-grad$<SEMICOLON>lower-interior.ref"
      -DSTATUS=0
      "-DEXPECT=Wrote the reference gradients to \"lower-interior\\.ref\""
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  set_tests_properties(ume_mpi_spike_reference PROPERTIES
    FIXTURES_REQUIRED ume_mpi_zone_mask_meshes
    FIXTURES_SETUP ume_mpi_spike_reference
    TIMEOUT 90)
  add_test(NAME ume_mpi_compare_spike_held
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>--compare$<SEMICOLON>lower-interior.ref"
      -DSTATUS=0
      "-DEXPECT=PE0 holds the reference's zone 1 at index 1.*PE0: 2 zones compared"
      "-DREJECT=no rank holds"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_compare_no_interior_zone
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=no-zones$<SEMICOLON>--compare$<SEMICOLON>lower-interior.ref"
      -DSTATUS=1
      "-DEXPECT=PE0: 0 zones compared.*Done\\..*ume_mpi: no rank holds the reference's zone 1 as an interior zone.*ume_mpi: a result check failed on at least one rank"
      "-DREJECT=Transport::abort"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_dump_grad_no_interior_zone
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=no-zones$<SEMICOLON>--dump-grad$<SEMICOLON>no-zones.ref"
      -DSTATUS=failure
      "-DEXPECT=Transport::abort: this rank holds no interior zones, and a spike run without --compare seeds one on every rank"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  set_tests_properties(
    ume_mpi_compare_spike_held ume_mpi_compare_no_interior_zone
    PROPERTIES
    FIXTURES_REQUIRED "ume_mpi_zone_mask_meshes;ume_mpi_spike_reference"
    TIMEOUT 90)
  set_tests_properties(ume_mpi_dump_grad_no_interior_zone PROPERTIES
    FIXTURES_REQUIRED ume_mpi_zone_mask_meshes
    TIMEOUT 90)
  add_test(NAME ume_mpi_argument_after_iteration_count
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=lower-interior$<SEMICOLON>-i$<SEMICOLON>2$<SEMICOLON>extra"
      -DSTATUS=1
      "-DEXPECT=unexpected argument \"extra\" after the basename.*Usage: ume_mpi \\[options\\] <basename>"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  # UME_CHECKSUMS prints a line per output on each rank, after the last timed
  # section (the renumbering, skipped on this mesh, is the last).  The mesh's
  # zone gradients are four zero Vec3s and its point gradients and face areas
  # are empty, so every value is fixed: an empty output hashes to the FNV-1a
  # offset basis.  Unset, or set to 0, it prints none.
  add_test(NAME ume_mpi_checksums
    COMMAND ${CMAKE_COMMAND}
      -DARGS=lower-interior
      -DENV=UME_CHECKSUMS=1
      -DSTATUS=0
      "-DEXPECT=Skipping renumbering.*checksum PE0 zgrad n=4 sum=0 hash=0243cfa845185aa5\n.*checksum PE0 pgrad n=0 sum=0 hash=cbf29ce484222325\n.*checksum PE0 zgrad_invert n=4 sum=0 hash=0243cfa845185aa5\n.*checksum PE0 pgrad_invert n=0 sum=0 hash=cbf29ce484222325\n.*checksum PE0 face_area n=0 sum=0 hash=cbf29ce484222325\n.*Done\\."
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_checksums_off_by_default
    COMMAND ${CMAKE_COMMAND}
      -DARGS=lower-interior
      -DSTATUS=0
      "-DEXPECT=Checking gradient result.*Done\\."
      "-DREJECT=checksum PE"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  add_test(NAME ume_mpi_checksums_zero_is_off
    COMMAND ${CMAKE_COMMAND}
      -DARGS=lower-interior
      -DENV=UME_CHECKSUMS=0
      -DSTATUS=0
      "-DEXPECT=Checking gradient result.*Done\\."
      "-DREJECT=checksum PE"
      ${_ume_mpi_check}
    WORKING_DIRECTORY ${_zone_mask_dir})
  set_tests_properties(
    ume_mpi_no_interior_zone ume_mpi_interior_zones_in_lower_half
    ume_mpi_nan_gradient_reported ume_mpi_long_basename ume_mpi_truncated_mesh
    ume_mpi_negative_iteration_count ume_mpi_trailing_garbage_iteration_count
    ume_mpi_iteration_count ume_mpi_missing_iteration_count
    ume_mpi_unknown_argument ume_mpi_argument_after_iteration_count
    ume_mpi_unknown_field ume_mpi_missing_field
    ume_mpi_quadratic_no_interior_zone
    ume_mpi_checksums ume_mpi_checksums_off_by_default
    ume_mpi_checksums_zero_is_off PROPERTIES
    FIXTURES_REQUIRED ume_mpi_zone_mask_meshes
    TIMEOUT 90)

  # ume_serial_not_a_mesh's file, which has to take the job down through
  # abort() as an unreadable partition does.
  if(NOT UME_SANITIZE)
    configure_file(
      ${_not_a_mesh} ${_zone_mask_dir}/not-a-mesh.00000.ume COPYONLY)
    add_test(NAME ume_mpi_not_a_mesh
      COMMAND ${CMAKE_COMMAND}
        -DARGS=not-a-mesh
        -DSTATUS=failure
        "-DEXPECT=Unable to read a mesh from file \"not-a-mesh\\.00000\\.ume\".*Transport::abort: this rank could not read its mesh file"
        ${_ume_mpi_check}
      WORKING_DIRECTORY ${_zone_mask_dir})
    set_tests_properties(ume_mpi_not_a_mesh PROPERTIES TIMEOUT 90)
  endif()
endif()

# Multi-rank tests

# Two ranks under the MPI launcher, for what a singleton cannot show: the
# virtual-rank map gathered from every rank, and one rank's Comm::MPI::abort
# taking the other down.  Opt-in, since the launcher's ranks talk over a local
# socket, which a sandboxed run may not be allowed to bind.
option(UME_MULTIRANK_TESTS
  "Register the ctests that run on two ranks under MPIEXEC_EXECUTABLE" OFF)
if(UME_MULTIRANK_TESTS AND TARGET ume_mpi AND MPIEXEC_EXECUTABLE)
  # The gathered virtual-rank map overflowed its array on two or more ranks:
  # each rank sent numpe ints to an array of one per rank.  Catch2 exits
  # nonzero when no case matches the name, so a renamed case fails here.
  add_test(NAME mpi_exchange_two_ranks
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:ume_tests>
      "comm MPI: exchange with empty remotes and map virtual ranks")
  set_tests_properties(mpi_exchange_two_ranks PROPERTIES TIMEOUT 120)

  # A rank that cannot read its partition file, missing or cut short, has to
  # take the job down with Comm::MPI::abort; returning from main instead left
  # the other rank waiting.  Rank 0 reads a whole copy of the singleton tests'
  # lower-interior mesh, and rank 1 has no file, or one cut short as in
  # ume_mpi_truncated_mesh.  ume_mpi_interior_zones_in_lower_half, the same
  # mesh whole on one rank, is the control.  MPIEXEC_PREFLAGS reach the
  # launcher; there are no MPIEXEC_POSTFLAGS, since ume_mpi and Catch2 would
  # take them for their own arguments.
  set(_two_rank_dir ${CMAKE_CURRENT_BINARY_DIR}/two_rank_meshes)
  file(MAKE_DIRECTORY ${_two_rank_dir})
  add_test(NAME ume_mpi_write_missing_partition_mesh
    COMMAND write_zone_mask_mesh
      ${_two_rank_dir}/missing.00000.ume 1 1 -1 -1)
  add_test(NAME ume_mpi_write_truncated_partition_mesh_0
    COMMAND write_zone_mask_mesh
      ${_two_rank_dir}/truncated.00000.ume 1 1 -1 -1)
  add_test(NAME ume_mpi_write_truncated_partition_mesh_1
    COMMAND write_zone_mask_mesh --drop-last=10
      ${_two_rank_dir}/truncated.00001.ume 1 1 -1 -1)
  # Rank 1 reads the NaN mesh of ume_mpi_nan_gradient_reported.
  add_test(NAME ume_mpi_write_mismatch_partition_mesh_0
    COMMAND write_zone_mask_mesh --numpe=2
      ${_two_rank_dir}/mismatch.00000.ume 1 1 -1 -1)
  add_test(NAME ume_mpi_write_mismatch_partition_mesh_1
    COMMAND write_zone_mask_mesh --interior-points=2 --mype=1 --numpe=2
      ${_two_rank_dir}/mismatch.00001.ume 1 1 -1 -1)
  set_tests_properties(
    ume_mpi_write_missing_partition_mesh
    ume_mpi_write_truncated_partition_mesh_0
    ume_mpi_write_truncated_partition_mesh_1
    ume_mpi_write_mismatch_partition_mesh_0
    ume_mpi_write_mismatch_partition_mesh_1 PROPERTIES
    FIXTURES_SETUP ume_mpi_two_rank_meshes)

  set(_two_rank_launcher
    ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS})
  list(JOIN _two_rank_launcher "$<SEMICOLON>" _two_rank_launcher)
  add_test(NAME ume_mpi_missing_partition_aborts
    COMMAND ${CMAKE_COMMAND}
      "-DLAUNCHER=${_two_rank_launcher}"
      -DARGS=${_two_rank_dir}/missing
      -DSTATUS=failure
      "-DEXPECT=Unable to open file \"[^\"]*/missing\\.00001\\.ume\" for reading\\..*Transport::abort: this rank could not read its mesh file"
      ${_ume_mpi_check})
  add_test(NAME ume_mpi_truncated_partition_aborts
    COMMAND ${CMAKE_COMMAND}
      "-DLAUNCHER=${_two_rank_launcher}"
      -DARGS=${_two_rank_dir}/truncated
      -DSTATUS=failure
      "-DEXPECT=Unable to read a mesh from file \"[^\"]*/truncated\\.00001\\.ume\"\\..*Transport::abort: this rank could not read its mesh file"
      ${_ume_mpi_check})
  # A mismatch on rank 1 alone fails every rank, and only after each has run
  # to the end: rank 0, which has none, is the one that says so on stderr.
  # The launcher merges the two ranks' stdout in either order.
  set(_rank_1_mismatch
    "PE1 pgrad != pgrad_invert P0 1: ${_nan_vec3} vs\\. ${_nan_vec3}")
  add_test(NAME ume_mpi_mismatch_on_one_rank_fails
    COMMAND ${CMAKE_COMMAND}
      "-DLAUNCHER=${_two_rank_launcher}"
      -DARGS=${_two_rank_dir}/mismatch
      -DSTATUS=nonzero
      "-DEXPECT=(${_rank_1_mismatch}.*Done\\.|Done\\..*${_rank_1_mismatch}).*ume_mpi: a result check failed on at least one rank"
      "-DREJECT=PE0 [pz]grad != [pz]grad_invert"
      ${_ume_mpi_check})
  set_tests_properties(
    ume_mpi_missing_partition_aborts ume_mpi_truncated_partition_aborts
    ume_mpi_mismatch_on_one_rank_fails
    PROPERTIES
    FIXTURES_REQUIRED ume_mpi_two_rank_meshes
    TIMEOUT 90)
elseif(UME_MULTIRANK_TESTS)
  # Asked for and not registered would let a run pass without them.
  message(FATAL_ERROR
    "UME_MULTIRANK_TESTS needs USE_MPI=ON and an MPI launcher; "
    "MPIEXEC_EXECUTABLE is \"${MPIEXEC_EXECUTABLE}\"")
endif()

#############################################################################
# End-to-end driver tests
#############################################################################
# The Catch2 sweep covers the decomposition itself; what these add is the file
# format seen from both ends, which no in-process test touches: gen_brick
# writes a mesh, ume_partition splits it and reads its own output back, and
# ume_serial audits the files as an unrelated program.

set(PARTITION_WORKDIR ${CMAKE_CURRENT_BINARY_DIR}/partition_e2e)
file(MAKE_DIRECTORY ${PARTITION_WORKDIR})

add_test(NAME partition_list_methods
  COMMAND ume_partition --list-methods)

add_test(NAME partition_gen_brick
  COMMAND gen_brick --tet-fraction 0.4 4 3 2 brick.ume
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_gen_brick PROPERTIES FIXTURES_SETUP brick)

# The --kokkos-* options are Ume::initialize()'s, which runs after the
# drivers read their own arguments.
add_test(NAME partition_gen_brick_kokkos_args
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:gen_brick>
    "-DARGS=--kokkos-num-threads=1$<SEMICOLON>--no-write$<SEMICOLON>2$<SEMICOLON>2$<SEMICOLON>2"
    -DSTATUS=0
    "-DEXPECT=^"
    "-DREJECT=unknown option"
    ${_exit_status_check})
add_test(NAME partition_kokkos_args
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_partition>
    "-DARGS=--kokkos-num-threads=1$<SEMICOLON>--ranks$<SEMICOLON>2$<SEMICOLON>--no-write$<SEMICOLON>brick.ume"
    -DSTATUS=0
    "-DEXPECT=^"
    "-DREJECT=unknown option"
    ${_exit_status_check}
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_kokkos_args PROPERTIES FIXTURES_REQUIRED brick)

# A cell size that is no size is a command-line error, exit status 2.
add_test(NAME partition_gen_brick_bad_spacing
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:gen_brick>
    "-DARGS=--spacing$<SEMICOLON>1$<SEMICOLON>0$<SEMICOLON>1$<SEMICOLON>--no-write$<SEMICOLON>2$<SEMICOLON>2$<SEMICOLON>2"
    -DSTATUS=2
    "-DEXPECT=gen_brick: brick: the cell size must be positive and finite"
    ${_exit_status_check})

# A mesh file that ends early is exit status 3, as one that will not open is.
add_test(NAME partition_truncated_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_partition>
    "-DARGS=--ranks$<SEMICOLON>2$<SEMICOLON>--no-write$<SEMICOLON>${_ume_serial_dir}/truncated-midway.00000.ume"
    -DSTATUS=3
    "-DEXPECT=ume_partition: cannot read a mesh from "
    ${_exit_status_check})
set_tests_properties(partition_truncated_mesh PROPERTIES
  FIXTURES_REQUIRED ume_serial_meshes)

# So is one with an array of the wrong length: two points with one coordinate.
# It is refused on reading, naming the array, before the method indexes it.
add_test(NAME partition_write_short_pcoord_mesh
  COMMAND write_zone_mask_mesh --interior-points=2 --pcoord-length=1
    ${_ume_serial_dir}/short-pcoord.00000.ume 1)
set_tests_properties(partition_write_short_pcoord_mesh PROPERTIES
  FIXTURES_SETUP partition_short_pcoord_mesh)
add_test(NAME partition_short_pcoord_mesh
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_partition>
    "-DARGS=--ranks$<SEMICOLON>2$<SEMICOLON>--no-write$<SEMICOLON>${_ume_serial_dir}/short-pcoord.00000.ume"
    -DSTATUS=3
    "-DEXPECT=ume_partition: \"[^\"]*/short-pcoord\\.00000\\.ume\" is not a usable mesh:\n  pcoord has 1 entries for 2 points\n"
    "-DREJECT=Method "
    ${_exit_status_check})
set_tests_properties(partition_short_pcoord_mesh PROPERTIES
  FIXTURES_REQUIRED partition_short_pcoord_mesh)

add_test(NAME partition_split
  COMMAND ume_partition --ranks 3 --method slab-x --audit --global-ids
          brick.ume part
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_split PROPERTIES
  FIXTURES_REQUIRED brick FIXTURES_SETUP parts)

foreach(rank 00000 00001 00002)
  add_test(NAME partition_audit_${rank}
    COMMAND ume_serial --audit part.${rank}.ume
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_audit_${rank} PROPERTIES
    FIXTURES_REQUIRED parts)
endforeach()

# --check needs every rank at once.  `linear` cuts far more faces than
# `slab-x`, so it exercises more cross-rank pairing.
add_test(NAME partition_cross_rank_check
  COMMAND ume_partition --ranks 4 --method linear --check --no-write brick.ume
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_cross_rank_check PROPERTIES
  FIXTURES_REQUIRED brick)

# Metrics need no partition mesh, so this is the sweep shape: --no-write, and
# a CSV that a second run appends its row to under the one header.
add_test(NAME partition_metrics_clean
  COMMAND ${CMAKE_COMMAND} -E rm -f metrics.csv
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_metrics_clean PROPERTIES FIXTURES_SETUP fresh)

add_test(NAME partition_metrics
  COMMAND ume_partition --ranks 4 --method slab-y --metrics
          --metrics-csv metrics.csv --comm-matrix comm.csv
          --no-write brick.ume
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_metrics PROPERTIES
  FIXTURES_REQUIRED "brick;fresh" FIXTURES_SETUP metrics)

add_test(NAME partition_metrics_append
  COMMAND ume_partition --ranks 2 --method linear
          --metrics-csv metrics.csv --no-write brick.ume
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_metrics_append PROPERTIES
  FIXTURES_REQUIRED "brick;metrics" FIXTURES_SETUP metrics_table)

# The driver's own path to rank placement; `linear` numbers its parts by zone
# index, so placement has the most to do.  --check confirms a renamed zone
# map survives the cross-rank comparison.  Through check_exit_status.cmake: a
# pass expression would pass a run that printed the placement and then failed
# --check, and WILL_FAIL a bad topology that crashed rather than refused.
add_test(NAME partition_topology
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_partition>
    "-DARGS=--ranks$<SEMICOLON>8$<SEMICOLON>--method$<SEMICOLON>linear$<SEMICOLON>--topology$<SEMICOLON>4x2$<SEMICOLON>--metrics$<SEMICOLON>--check$<SEMICOLON>--no-write$<SEMICOLON>brick.ume"
    -DSTATUS=0
    "-DEXPECT=Topology 4x2: [0-9]+ element-hops"
    ${_exit_status_check}
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_topology PROPERTIES FIXTURES_REQUIRED brick)

# A command-line error is ume_partition's exit status 2.
add_test(NAME partition_topology_bad
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_partition>
    "-DARGS=--ranks$<SEMICOLON>8$<SEMICOLON>--topology$<SEMICOLON>4x0$<SEMICOLON>--no-write$<SEMICOLON>brick.ume"
    -DSTATUS=2
    "-DEXPECT=--topology: bad machine topology \"4x0\""
    ${_exit_status_check}
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_topology_bad PROPERTIES FIXTURES_REQUIRED brick)

# A rank written without ghosts has none to give it away, and decomposing it
# again would treat its shared entities as interior.  Refused as bad input,
# exit status 2.
add_test(NAME partition_split_no_ghosts
  COMMAND ume_partition --ghosts none --ranks 4 --method block brick.ume
          no-ghosts
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_split_no_ghosts PROPERTIES
  FIXTURES_REQUIRED brick FIXTURES_SETUP no_ghosts_parts)
add_test(NAME partition_refuses_a_rank
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_partition>
    "-DARGS=--ranks$<SEMICOLON>2$<SEMICOLON>--method$<SEMICOLON>block$<SEMICOLON>no-ghosts.00001.ume$<SEMICOLON>no-ghosts-again"
    -DSTATUS=2
    "-DEXPECT=ume_partition: build_decomposition: the input is not a serial mesh. it is rank 1 of 4\n"
    "-DREJECT=  rank 0: "
    ${_exit_status_check}
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_refuses_a_rank PROPERTIES
  FIXTURES_REQUIRED no_ghosts_parts)

# One header and two rows, which is what makes the file plottable.
add_test(NAME partition_metrics_table
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=${CMAKE_COMMAND}
    "-DARGS=-E$<SEMICOLON>cat$<SEMICOLON>metrics.csv"
    -DSTATUS=0
    "-DEXPECT=^method,[^\n]*\nslab-y,4,[^\n]*\nlinear,2,"
    ${_exit_status_check}
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_metrics_table PROPERTIES
  FIXTURES_REQUIRED metrics_table)

#############################################################################
# Optional partitioning libraries
#############################################################################
# The Catch2 sweep already runs the library methods; these add the driver's
# path to them, which a missing link line could break.

if(NOT METIS_NOT_FOUND)
  message(STATUS "Tests: METIS is available, so the metis-* methods are tested")
  add_test(NAME partition_metis
    COMMAND ume_partition --ranks 4 --method metis-kway-cut --check --metrics
            --no-write brick.ume
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_metis PROPERTIES FIXTURES_REQUIRED brick)
else()
  message(STATUS "Tests: no METIS, so the metis-* methods are not tested")
endif()

if(NOT KAHYPAR_NOT_FOUND)
  message(STATUS
    "Tests: Mt-KaHyPar is available, so the kahypar* methods are tested")
  # `kahypar-det` rather than `kahypar`, so that a failure here reproduces.
  add_test(NAME partition_kahypar
    COMMAND ume_partition --ranks 4 --method kahypar-det --check --metrics
            --no-write brick.ume
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_kahypar PROPERTIES FIXTURES_REQUIRED brick)
else()
  message(STATUS
    "Tests: no Mt-KaHyPar, so the kahypar* methods are not tested")
endif()

# An unrelated program reads all three files back, audits each, and checks
# them against each other.
add_test(NAME partition_audit_all
  COMMAND ume_serial --audit part.00000.ume part.00001.ume part.00002.ume
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_audit_all PROPERTIES FIXTURES_REQUIRED parts)

# The flag is recognized wherever it sits among the file names.
# Through check_exit_status.cmake, since a pass expression alone would accept
# an audit that printed its cross-rank heading and then failed.
add_test(NAME partition_audit_flag_last
  COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:ume_serial>
    "-DARGS=part.00000.ume$<SEMICOLON>part.00001.ume$<SEMICOLON>part.00002.ume$<SEMICOLON>--audit"
    -DSTATUS=0
    "-DEXPECT=Cross-rank check\n"
    ${_exit_status_check}
  WORKING_DIRECTORY ${PARTITION_WORKDIR})
set_tests_properties(partition_audit_flag_last PROPERTIES
  FIXTURES_REQUIRED parts)

#############################################################################
# Reference meshes
#############################################################################
# These files come from the reference application through txt2bin, not from
# this project, so where they differ from Brick_Mesh and Decompose it is the
# audit that is wrong.  Connectivity UME's operators never read, such as
# `m:s>s5`, is read by the reference application's, so it is still part of
# the format.
#
# They are not in this tree (pipe_3d alone is eight ranks of tens of millions
# of sides).  Point UME_DATA_DIR at a checkout to register them:
#
#   cmake -DUME_DATA_DIR=/path/to/UME-data ...
#
# Each directory holding .ume files becomes one test given all of them, so a
# multi-rank set also gets the cross-rank check.  The globs run at configure
# time: a dataset added later needs a re-configure.

set(UME_DATA_DIR "" CACHE PATH
  "Directory of reference .ume datasets to audit; empty to skip them")

if(UME_DATA_DIR)
  if(NOT IS_DIRECTORY ${UME_DATA_DIR})
    message(FATAL_ERROR
      "UME_DATA_DIR=${UME_DATA_DIR} is not a directory.  Unset it to skip the "
      "reference-mesh tests; a typo must not silently skip them instead.")
  endif()

  file(GLOB_RECURSE ume_data_files "${UME_DATA_DIR}/*.ume")
  set(ume_data_dirs "")
  foreach(f ${ume_data_files})
    get_filename_component(d ${f} DIRECTORY)
    list(APPEND ume_data_dirs ${d})
  endforeach()
  list(REMOVE_DUPLICATES ume_data_dirs)
  list(SORT ume_data_dirs)

  if(NOT ume_data_dirs)
    message(FATAL_ERROR
      "UME_DATA_DIR=${UME_DATA_DIR} holds no .ume files.  Unset it to skip "
      "the reference-mesh tests.")
  endif()

  foreach(d ${ume_data_dirs})
    # One dataset: every rank of it, in rank order, in one invocation.
    file(GLOB ranks "${d}/*.ume")
    list(SORT ranks)
    list(LENGTH ranks nranks)

    file(RELATIVE_PATH name ${UME_DATA_DIR} ${d})
    string(REGEX REPLACE "[^A-Za-z0-9_]" "_" name "${name}")

    add_test(NAME reference_audit_${name}
      COMMAND ume_serial --audit ${ranks})
    # These audits take minutes, which the default timeout does not fit.
    set_tests_properties(reference_audit_${name} PROPERTIES TIMEOUT 1800)

    message(STATUS
      "Tests: reference dataset ${name} (${nranks} file(s)) is audited")
  endforeach()
else()
  message(STATUS
    "Tests: UME_DATA_DIR is unset, so the reference meshes are not audited")
endif()

#############################################################################
# Multi-rank tests
#############################################################################

if(TARGET ume_mpi AND MPIEXEC_EXECUTABLE)
  message(STATUS "Tests: MPI is available (${MPIEXEC_EXECUTABLE})")

  # Open MPI gives a run one slot per core and refuses -n 3 on the two-core
  # GitHub runners unless told to oversubscribe.  The flag is Open MPI's own,
  # so it is passed only when the launcher is Open MPI; MPICH's hydra needs
  # no telling.
  execute_process(COMMAND ${MPIEXEC_EXECUTABLE} --version
    OUTPUT_VARIABLE _mpiexec_version ERROR_VARIABLE _mpiexec_version)
  if(_mpiexec_version MATCHES "Open MPI|OpenRTE")
    set(_oversubscribe --oversubscribe)
  else()
    set(_oversubscribe)
  endif()

  # The partitions run under ume_mpi, over a Transport that really
  # communicates.
  add_test(NAME partition_mpi_run
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 ${_oversubscribe}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:ume_mpi> ${MPIEXEC_POSTFLAGS}
            part
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_mpi_run PROPERTIES FIXTURES_REQUIRED parts)

  #########################################################################
  # Does a partitioned run still compute the same physics?
  #########################################################################
  # This runs the gradient on 3 ranks and compares it, zone for zone, with
  # the same binary on one.  `test_loopback.cc` checks the same in every
  # build; this adds a real MPI Transport, real per-rank files, and the .gid
  # side-car that lines them up.
  #
  # A one-rank partition is bit-identical to its input, so it serves as the
  # reference; it gets a --ranks 1 split of its own so that the reference and
  # the run are two decompositions of one mesh.

  add_test(NAME partition_split_reference
    COMMAND ume_partition --ranks 1 --method linear --global-ids
            brick.ume ref
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_split_reference PROPERTIES
    FIXTURES_REQUIRED brick FIXTURES_SETUP refpart)

  add_test(NAME partition_mpi_reference
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:ume_mpi> ${MPIEXEC_POSTFLAGS}
            ref --dump-grad zgrad.ref
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_mpi_reference PROPERTIES
    FIXTURES_REQUIRED refpart FIXTURES_SETUP zgradref)

  # Relative and not zero: partitioning reorders the accumulation in gradzatz.
  add_test(NAME partition_mpi_compare
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 ${_oversubscribe}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:ume_mpi> ${MPIEXEC_POSTFLAGS}
            part --compare zgrad.ref --tol 1e-12
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_mpi_compare PROPERTIES
    FIXTURES_REQUIRED "parts;zgradref")

  # The same comparison on three ranks of which the last has no zones: a
  # two-part zone map given to --ranks 3.  Only the rank that holds the
  # reference's zone seeds it, so the empty rank runs, and compares nothing.
  add_test(NAME partition_split_empty_rank_map
    COMMAND ume_partition --ranks 2 --method slab-x
            --dump-zone-map empty_rank.map --no-write brick.ume
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_split_empty_rank_map PROPERTIES
    FIXTURES_REQUIRED brick FIXTURES_SETUP emptyrankmap)
  add_test(NAME partition_split_empty_rank
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:ume_partition>
      "-DARGS=--ranks$<SEMICOLON>3$<SEMICOLON>--zone-map$<SEMICOLON>empty_rank.map$<SEMICOLON>--global-ids$<SEMICOLON>brick.ume$<SEMICOLON>emptyrank"
      -DSTATUS=0
      "-DEXPECT=rank 2: 0\\+0 zones.*warning: 1 of 3 parts have no zones"
      ${_exit_status_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_split_empty_rank PROPERTIES
    FIXTURES_REQUIRED "brick;emptyrankmap" FIXTURES_SETUP emptyrankpart)
  set(_three_rank_launcher ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3
    ${_oversubscribe} ${MPIEXEC_PREFLAGS})
  list(JOIN _three_rank_launcher "$<SEMICOLON>" _three_rank_launcher)
  add_test(NAME partition_mpi_compare_empty_rank
    COMMAND ${CMAKE_COMMAND}
      "-DLAUNCHER=${_three_rank_launcher}"
      -DPROGRAM=$<TARGET_FILE:ume_mpi>
      "-DARGS=emptyrank$<SEMICOLON>--compare$<SEMICOLON>zgrad.ref$<SEMICOLON>--tol$<SEMICOLON>1e-12"
      -DSTATUS=0
      "-DEXPECT=PE2: 0 zones compared"
      "-DREJECT=Transport::abort|no rank holds|off by "
      ${_exit_status_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_mpi_compare_empty_rank PROPERTIES
    FIXTURES_REQUIRED "emptyrankpart;zgradref" TIMEOUT 90)

  # The spike's gradients are zero outside its stencil, so the comparison
  # above passes with the point gradients' exchange left out; the quadratic
  # field's are nonzero along every rank boundary.  The field comes from the
  # reference.
  add_test(NAME partition_mpi_reference_quadratic
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:ume_mpi> ${MPIEXEC_POSTFLAGS}
            ref --field quadratic --dump-grad zgrad_quadratic.ref
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_mpi_reference_quadratic PROPERTIES
    FIXTURES_REQUIRED refpart FIXTURES_SETUP zgradrefquad)
  add_test(NAME partition_mpi_compare_quadratic
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 ${_oversubscribe}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:ume_mpi> ${MPIEXEC_POSTFLAGS}
            part --compare zgrad_quadratic.ref --tol 1e-12
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_mpi_compare_quadratic PROPERTIES
    FIXTURES_REQUIRED "parts;zgradrefquad")

  # The same references written and read by ume_mpi as a singleton, so that
  # they need no launcher.  Under quadratic the two kernels have to agree, and
  # a comparison with no --field has to take the field from the reference: a
  # spike run would not match it.
  set(_field_check -DPROGRAM=$<TARGET_FILE:ume_mpi> ${_exit_status_check})
  add_test(NAME partition_field_reference_quadratic
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=ref$<SEMICOLON>--field$<SEMICOLON>quadratic$<SEMICOLON>--dump-grad$<SEMICOLON>zgrad_quadratic_1.ref"
      -DSTATUS=0
      "-DEXPECT=Wrote the reference gradients to \"zgrad_quadratic_1\\.ref\""
      "-DREJECT=[pz]grad != [pz]grad_invert"
      ${_field_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  add_test(NAME partition_field_reference_spike
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=ref$<SEMICOLON>--dump-grad$<SEMICOLON>zgrad_spike_1.ref"
      -DSTATUS=0
      "-DEXPECT=Wrote the reference gradients to \"zgrad_spike_1\\.ref\""
      ${_field_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_field_reference_quadratic
    partition_field_reference_spike PROPERTIES
    FIXTURES_REQUIRED refpart FIXTURES_SETUP fieldrefs)
  # The default writes version 1, which a ume_mpi from before --field reads;
  # the quadratic header is the control.
  add_test(NAME partition_field_spike_writes_version_1
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=${CMAKE_COMMAND}
      "-DARGS=-E$<SEMICOLON>cat$<SEMICOLON>zgrad_spike_1.ref"
      -DSTATUS=0
      "-DEXPECT=^ume_grad 1[\r\n]+spike [0-9]+[\r\n]+zones [0-9]+[\r\n]"
      ${_exit_status_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  add_test(NAME partition_field_quadratic_writes_version_2
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=${CMAKE_COMMAND}
      "-DARGS=-E$<SEMICOLON>cat$<SEMICOLON>zgrad_quadratic_1.ref"
      -DSTATUS=0
      "-DEXPECT=^ume_grad 2[\r\n]+field quadratic[\r\n]+spike -1[\r\n]+zones [0-9]+[\r\n]"
      ${_exit_status_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_field_spike_writes_version_1
    partition_field_quadratic_writes_version_2 PROPERTIES
    FIXTURES_REQUIRED fieldrefs)
  add_test(NAME partition_field_compare_quadratic
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=ref$<SEMICOLON>--compare$<SEMICOLON>zgrad_quadratic_1.ref"
      -DSTATUS=0
      "-DEXPECT=zones compared, worst error [^\r\n]* of "
      "-DREJECT=off by |holds the reference's zone"
      ${_field_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  # A version 1 reference, which names no field, means spike.
  add_test(NAME partition_field_compare_spike
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=ref$<SEMICOLON>--compare$<SEMICOLON>zgrad_spike_1.ref"
      -DSTATUS=0
      "-DEXPECT=holds the reference's zone .*zones compared, worst error [^\r\n]* of "
      "-DREJECT=off by "
      ${_field_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  # A --field that agrees with the reference is the control for the two
  # contradictions.
  add_test(NAME partition_field_agrees
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=ref$<SEMICOLON>--field$<SEMICOLON>quadratic$<SEMICOLON>--compare$<SEMICOLON>zgrad_quadratic_1.ref"
      -DSTATUS=0
      "-DEXPECT=zones compared, worst error [^\r\n]* of "
      "-DREJECT=off by "
      ${_field_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  add_test(NAME partition_field_contradicts_quadratic
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=ref$<SEMICOLON>--field$<SEMICOLON>spike$<SEMICOLON>--compare$<SEMICOLON>zgrad_quadratic_1.ref"
      -DSTATUS=1
      "-DEXPECT=--field spike contradicts \"zgrad_quadratic_1\\.ref\", which is a quadratic reference.*Usage: ume_mpi"
      ${_field_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  add_test(NAME partition_field_contradicts_spike
    COMMAND ${CMAKE_COMMAND}
      "-DARGS=ref$<SEMICOLON>--field$<SEMICOLON>quadratic$<SEMICOLON>--compare$<SEMICOLON>zgrad_spike_1.ref"
      -DSTATUS=1
      "-DEXPECT=--field quadratic contradicts \"zgrad_spike_1\\.ref\", which is a spike reference.*Usage: ume_mpi"
      ${_field_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_field_compare_quadratic
    partition_field_compare_spike partition_field_agrees
    partition_field_contradicts_quadratic partition_field_contradicts_spike
    PROPERTIES FIXTURES_REQUIRED "refpart;fieldrefs")

  # Malformed version 2 headers.  Every rank reads the reference, so one that
  # cannot takes the job down.
  set(_bad_ref_dir ${CMAKE_CURRENT_BINARY_DIR}/bad_references)
  file(MAKE_DIRECTORY ${_bad_ref_dir})
  file(WRITE ${_bad_ref_dir}/version3.ref "ume_grad 3\n")
  file(WRITE ${_bad_ref_dir}/no-field.ref "ume_grad 2\nspike -1\nzones 0\n")
  file(WRITE ${_bad_ref_dir}/cubic.ref
    "ume_grad 2\nfield cubic\nspike -1\nzones 0\n")
  file(WRITE ${_bad_ref_dir}/quadratic-spike.ref
    "ume_grad 2\nfield quadratic\nspike 3\nzones 0\n")
  foreach(_bad IN ITEMS
      "version3|is not a version 1 or 2 gradient reference"
      "no-field|has no field line after its version"
      "cubic|names an unknown field \"cubic\""
      "quadratic-spike|is a quadratic reference, which spikes no zone, but its spike line names zone 3")
    string(REPLACE "|" ";" _bad "${_bad}")
    list(GET _bad 0 _name)
    list(GET _bad 1 _why)
    add_test(NAME partition_field_bad_reference_${_name}
      COMMAND ${CMAKE_COMMAND}
        "-DARGS=ref$<SEMICOLON>--compare$<SEMICOLON>${_bad_ref_dir}/${_name}.ref"
        -DSTATUS=failure
        "-DEXPECT=${_name}\\.ref\" ${_why}.*Transport::abort: this rank could not read the reference"
        ${_field_check}
      WORKING_DIRECTORY ${PARTITION_WORKDIR})
    set_tests_properties(partition_field_bad_reference_${_name} PROPERTIES
      FIXTURES_REQUIRED refpart)
  endforeach()

  # A NaN gradient has to fail the comparison (`err > allowed` is false for a
  # NaN).  One point of the reference partition is moved to NaN;
  # partition_mpi_compare_ref, the same run on the intact partition, is the
  # control.  Both run ume_mpi as a singleton, so the exit status is the
  # driver's own.
  add_test(NAME partition_nan_point_mesh
    COMMAND point_mesh move ref.00000.ume nan.00000.ume 0 nan,nan,nan
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  add_test(NAME partition_nan_point_gid
    COMMAND ${CMAKE_COMMAND} -E copy ref.00000.gid nan.00000.gid
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_nan_point_mesh partition_nan_point_gid
    PROPERTIES FIXTURES_REQUIRED refpart FIXTURES_SETUP nanpart)
  add_test(NAME partition_mpi_compare_ref
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:ume_mpi>
      "-DARGS=ref$<SEMICOLON>--compare$<SEMICOLON>zgrad.ref"
      -DSTATUS=0
      "-DEXPECT=zones compared, worst error [^\r\n]* of "
      "-DREJECT=off by "
      ${_exit_status_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_mpi_compare_ref PROPERTIES
    FIXTURES_REQUIRED "refpart;zgradref")
  # glibc prints a NaN with its sign bit, so "-nan" on x86-64.
  add_test(NAME partition_mpi_compare_nan
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:ume_mpi>
      "-DARGS=nan$<SEMICOLON>--compare$<SEMICOLON>zgrad.ref"
      -DSTATUS=1
      "-DEXPECT=off by -?nan[\r\n]"
      ${_exit_status_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
  set_tests_properties(partition_mpi_compare_nan PROPERTIES
    FIXTURES_REQUIRED "nanpart;zgradref")
  # A reference only some ranks can read has to take the job down, as an
  # unreadable partition does; one rank shows abort() rather than a return.
  add_test(NAME partition_mpi_compare_unreadable
    COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:ume_mpi>
      "-DARGS=ref$<SEMICOLON>--compare$<SEMICOLON>no-such.ref"
      -DSTATUS=failure
      "-DEXPECT=\"no-such\\.ref\" for reading.*Transport::abort: this rank could not read the reference"
      ${_exit_status_check}
    WORKING_DIRECTORY ${PARTITION_WORKDIR})
else()
  message(STATUS "Tests: no MPI, so multi-rank tests are not registered")
endif()
