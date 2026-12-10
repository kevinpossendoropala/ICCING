# ICCING tests, built with -DICCING_BUILD_TESTS=ON and run with ctest:
#   ctest --test-dir build --output-on-failure
# Labels select a group (ctest -L <label>):
#   unit     GoogleTest tests of single functions and of reading configs
#   cli      the command line: options, and errors that must stop the run
#   example  examples/iccing.conf: runs, repeats, conserves energy and charge, and matches
#            the reference outputs in tests/reference/example

#------------------------------------------------------------------------------
# GoogleTest: an installed one, else downloaded
#------------------------------------------------------------------------------
find_package(GTest 1.10 CONFIG QUIET)
if(GTest_FOUND)
  message(STATUS "GoogleTest ${GTest_VERSION} found")
else()
  message(STATUS "GoogleTest not found: downloading 1.15.2")
  if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
  endif()
  include(FetchContent)
  FetchContent_Declare(googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.tar.gz
    URL_HASH SHA256=7b42b4d6ed48810c5362c265a17faebe90dc2373c885e5216439d37927f02926)
  set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(googletest)
endif()
include(GoogleTest)

#------------------------------------------------------------------------------
# Unit tests
#------------------------------------------------------------------------------
add_executable(iccing_unit_tests
  test_functions.cpp
  test_mask.cpp
  test_bounds.cpp
  test_config.cpp)
target_link_libraries(iccing_unit_tests PRIVATE iccing_core iccing_options GTest::gtest_main)
# GSL may come linked to OpenBLAS, which starts a thread per core when it is loaded: on a
# many-core node, tests run in parallel then fail to create threads
set(test_environment OPENBLAS_NUM_THREADS=1)
gtest_discover_tests(iccing_unit_tests PROPERTIES LABELS unit ENVIRONMENT ${test_environment})

#------------------------------------------------------------------------------
# Command line
#------------------------------------------------------------------------------
set(run_script ${CMAKE_CURRENT_SOURCE_DIR}/run.cmake)
set(cli_dir ${CMAKE_CURRENT_BINARY_DIR}/cli)
file(MAKE_DIRECTORY ${cli_dir})
file(WRITE ${cli_dir}/typo.conf "eos_fiel Input/derv21.dat\n")
file(WRITE ${cli_dir}/missing_table.conf
  "trento_input_dir examples/trento\n"
  "eos_file Input/derv21.dat\n"
  "quark_input_file \"${cli_dir}/no_such_file.dat\"\n"
  "output_dir \"${cli_dir}/missing_table\"\n")

# iccing_cli_test(<name> [ARG <argument>] [EXIT <status>] [STDOUT <regex>] [STDERR <regex>])
function(iccing_cli_test name)
  cmake_parse_arguments(PARSE_ARGV 1 T "" "ARG;EXIT;STDOUT;STDERR" "")
  set(defines -DPROGRAM=$<TARGET_FILE:iccing> -DWORKDIR=${PROJECT_SOURCE_DIR})
  foreach(key ARG EXIT STDOUT STDERR)
    if(DEFINED T_${key})
      list(APPEND defines "-D${key}=${T_${key}}")
    endif()
  endforeach()
  add_test(NAME cli.${name} COMMAND ${CMAKE_COMMAND} ${defines} -P ${run_script})
  set_tests_properties(cli.${name} PROPERTIES LABELS cli ENVIRONMENT ${test_environment})
endfunction()

iccing_cli_test(help           ARG --help    STDOUT "^Usage: .*iccing <config file>")
iccing_cli_test(version        ARG --version STDOUT "^ICCING ${PROJECT_VERSION}")
iccing_cli_test(print_defaults ARG --print-defaults STDOUT "seed  +0")
iccing_cli_test(no_arguments   EXIT 1 STDERR "^Usage: ")
iccing_cli_test(missing_config ARG no_such.conf EXIT 1
                STDERR "iccing: error: cannot open config file 'no_such.conf'")
iccing_cli_test(unknown_parameter ARG ${cli_dir}/typo.conf EXIT 1
                STDERR "typo.conf:1: unknown parameter 'eos_fiel' \\(did you mean 'eos_file'\\?\\)")
iccing_cli_test(missing_table  ARG ${cli_dir}/missing_table.conf EXIT 1
                STDERR "iccing: error: cannot open .*no_such_file.dat")

#------------------------------------------------------------------------------
# The example event
#------------------------------------------------------------------------------
add_executable(iccing_check iccing_check.cpp)
target_link_libraries(iccing_check PRIVATE iccing_options)

# examples/iccing.conf, writing to the build tree; it is run from the top of the source
# tree, where its relative paths point
set(example_config ${PROJECT_SOURCE_DIR}/examples/iccing.conf)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${example_config})
file(READ ${example_config} example_text)
set(example_dir ${CMAKE_CURRENT_BINARY_DIR}/example)
foreach(run run1 run2)
  string(REGEX REPLACE "(^|\n)output_dir[^\n]*" "\\1output_dir \"${example_dir}/${run}\""
         config "${example_text}")
  if(config STREQUAL example_text)
    message(FATAL_ERROR "${example_config} has no output_dir line")
  endif()
  file(WRITE ${example_dir}/${run}.conf "${config}")

  add_test(NAME example.${run}
           COMMAND ${CMAKE_COMMAND} -DPROGRAM=$<TARGET_FILE:iccing> -DARG=${example_dir}/${run}.conf
                   -DWORKDIR=${PROJECT_SOURCE_DIR} -DCLEAN=${example_dir}/${run} -DQUIET=ON
                   -P ${run_script})
  set_tests_properties(example.${run} PROPERTIES FIXTURES_SETUP example_${run})
endforeach()

add_test(NAME example.reproducible
         COMMAND iccing_check compare --exact ${example_dir}/run1 ${example_dir}/run2)
set_tests_properties(example.reproducible PROPERTIES FIXTURES_REQUIRED "example_run1;example_run2")

add_test(NAME example.conservation COMMAND iccing_check conservation ${example_dir}/run1 0)
set_tests_properties(example.conservation PROPERTIES FIXTURES_REQUIRED example_run1)

# After a change that is meant to change the outputs, update the reference with
#   build/tests/iccing_check snapshot build/tests/example/run1 tests/reference/example
add_test(NAME example.reference
         COMMAND iccing_check compare ${CMAKE_CURRENT_SOURCE_DIR}/reference/example ${example_dir}/run1)
set_tests_properties(example.reference PROPERTIES FIXTURES_REQUIRED example_run1)

set_tests_properties(example.run1 example.run2 example.reproducible example.conservation
                     example.reference
                     PROPERTIES LABELS example ENVIRONMENT "${test_environment};OMP_NUM_THREADS=1"
                     TIMEOUT 300)
