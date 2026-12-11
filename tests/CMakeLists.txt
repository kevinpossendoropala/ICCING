# ICCING tests, built with -DICCING_BUILD_TESTS=ON and run with ctest:
#   ctest --test-dir build --output-on-failure
# Labels select a group (ctest -L <label>):
#   unit     GoogleTest tests of single functions and of reading configs
#   cli      the command line: options, and errors that must stop the run
#   example  examples/iccing.conf: runs, repeats, conserves energy and charge, and matches
#            the reference outputs in tests/reference/example
#   modes    the example event with other settings (Green's functions, profiles, outputs):
#            the run must end without an error
#   quarantine  known issues: reported, not fixed, expected to fail (never blocking)
#   python   pytest on tests/python

if(CMAKE_VERSION VERSION_LESS 3.22)
  message(FATAL_ERROR "ICCING_BUILD_TESTS needs CMake >= 3.22 (gtest_discover_tests TEST_FILTER)")
endif()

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
# A TEST of the suite "KnownIssue" states what is expected where the code does something
# else: a problem that is reported and not fixed. It gets the label "quarantine", so it runs
# and is shown without blocking (ctest -LE quarantine / ctest -L quarantine).
gtest_discover_tests(iccing_unit_tests TEST_FILTER "-KnownIssue.*"
                     PROPERTIES LABELS unit ENVIRONMENT ${test_environment})
gtest_discover_tests(iccing_unit_tests TEST_FILTER "KnownIssue.*"
                     PROPERTIES LABELS quarantine ENVIRONMENT ${test_environment})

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

#------------------------------------------------------------------------------
# Other settings on the example event: each must run to the end
#------------------------------------------------------------------------------
set(greens_settings
  "background_attractor_file Greens_Function/BackgroundAttractorRTA.txt"
  "greens_functions_file Greens_Function/GreensFunctionsRTA_New.txt"
  "greens_functions_points 128" "greens_functions_chunks 400"
  "c_infinity 0.8846609" "eta_over_s 0.047" "tau_hydro 1.0")

# iccing_mode_test(<name> <config line>...): examples/iccing.conf with these lines added
# (a later line replaces an earlier one), output in the build tree
function(iccing_mode_test name)
  string(REGEX REPLACE "(^|\n)output_dir[^\n]*" "\\1output_dir \"${example_dir}/${name}\""
         config "${example_text}")
  foreach(line ${ARGN})
    string(REGEX MATCH "^[^ ]+" key "${line}")
    string(REGEX REPLACE "(^|\n)${key} [^\n]*" "\\1" config "${config}")
    string(APPEND config "\n${line}")
  endforeach()
  file(WRITE ${example_dir}/${name}.conf "${config}\n")
  add_test(NAME modes.${name}
           COMMAND ${CMAKE_COMMAND} -DPROGRAM=$<TARGET_FILE:iccing> -DARG=${example_dir}/${name}.conf
                   -DWORKDIR=${PROJECT_SOURCE_DIR} -DCLEAN=${example_dir}/${name} -P ${run_script})
  set_tests_properties(modes.${name} PROPERTIES LABELS modes TIMEOUT 300
                       ENVIRONMENT "${test_environment};OMP_NUM_THREADS=1"
                       FIXTURES_SETUP mode_${name})
endfunction()

iccing_mode_test(greens_evolution_1 "greens_evolution 1" ${greens_settings})
iccing_mode_test(greens_evolution_2 "greens_evolution 2" "density_profile_type Greens" ${greens_settings})
iccing_mode_test(gaussian "density_profile_type Gaussian")
iccing_mode_test(uniform "density_profile_type Uniform")
iccing_mode_test(uds "charge_type UDS")
iccing_mode_test(full_grid_output "output_type 0")
iccing_mode_test(repeat_event "repeat_event 1")
iccing_mode_test(charge_limit "max_charge_to_energy 1")
iccing_mode_test(mv_dipole "dipole_model MV" "quark_input_file Input/MV_Chemistry_1MeV.dat")
iccing_mode_test(eccentricity_coc "eccentricity_type COC")
iccing_mode_test(fixed_chemistry "up_chem 0.1" "down_chem 0.07" "strange_chem 0.05" "perturbative_regime 1")

# Known issue: GreensFunctions never frees its spline tables and accelerators, so a build with
# the address sanitizer reports leaks in every run that loads them. In such a build these two
# runs carry the label quarantine as well (they still pass in a normal build).
if(ICCING_SANITIZE MATCHES "address|leak")
  set_tests_properties(modes.greens_evolution_1 modes.greens_evolution_2
                       PROPERTIES LABELS "modes;quarantine")
endif()

# Known issues on whole runs (label quarantine: expected to fail, never blocking).
# - A Uniform quark profile is a disc of ones, not a normalised profile: each quark deposits
#   its charge times the number of cells of the disc, and the total energy changes (3.7% here).
# - With greens_evolution 2 the quark and the antiquark of a pair are spread with Green's
#   functions at different w-tilde, so the net charge does not cancel to rounding (3e-6 here,
#   against 3e-8 without).
add_test(NAME known_issue.uniform_profile_conserves_energy
         COMMAND iccing_check conservation ${example_dir}/uniform 0)
set_tests_properties(known_issue.uniform_profile_conserves_energy PROPERTIES
                     FIXTURES_REQUIRED mode_uniform LABELS quarantine)
add_test(NAME known_issue.greens_evolution_2_net_charge_is_zero
         COMMAND iccing_check conservation ${example_dir}/greens_evolution_2 0)
set_tests_properties(known_issue.greens_evolution_2_net_charge_is_zero PROPERTIES
                     FIXTURES_REQUIRED mode_greens_evolution_2 LABELS quarantine)

#------------------------------------------------------------------------------
# pytest on tests/python (skipped, with a message, without Python or pytest)
#------------------------------------------------------------------------------
set(Python3_FIND_STRATEGY LOCATION)
set(Python3_FIND_VIRTUALENV STANDARD)
set(Python3_FIND_UNVERSIONED_NAMES FIRST)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import pytest, numpy, scipy, yaml"
                  RESULT_VARIABLE python_modules_missing OUTPUT_QUIET ERROR_QUIET)
endif()
if(NOT Python3_FOUND OR python_modules_missing)
  message(STATUS "Python with pytest, numpy, scipy and PyYAML not found: the Python tests are not registered")
else()
  add_test(NAME python_tests
           COMMAND ${Python3_EXECUTABLE} -m pytest ${CMAKE_CURRENT_SOURCE_DIR}/python -q -p no:cacheprovider
           WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
  set_tests_properties(python_tests PROPERTIES LABELS python TIMEOUT 600
                       ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
endif()
