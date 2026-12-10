# Runs a program and checks its exit status and output; used by tests/CMakeLists.txt.
#
#   cmake -DPROGRAM=<program> [-DARG=<argument>] [-DWORKDIR=<dir>] [-DCLEAN=<dir>]
#         [-DEXIT=<status>] [-DSTDOUT=<regex>] [-DSTDERR=<regex>] [-DQUIET=ON] -P run.cmake
#
#   ARG      the one argument passed to the program (none if unset)
#   WORKDIR  working directory of the program
#   CLEAN    directory removed before the run, so no file is left over from an earlier one
#   EXIT     expected exit status (default 0)
#   STDOUT, STDERR  regular expressions the output must match
#   QUIET    the program must write nothing to stderr (no warnings)

if(NOT DEFINED PROGRAM)
  message(FATAL_ERROR "run.cmake: PROGRAM is not set")
endif()
if(NOT DEFINED EXIT)
  set(EXIT 0)
endif()
if(NOT DEFINED WORKDIR)
  set(WORKDIR "${CMAKE_CURRENT_BINARY_DIR}")
endif()
if(DEFINED CLEAN)
  file(REMOVE_RECURSE "${CLEAN}")
endif()

set(command "${PROGRAM}")
if(DEFINED ARG)
  list(APPEND command "${ARG}")
endif()
execute_process(COMMAND ${command}
                WORKING_DIRECTORY "${WORKDIR}"
                RESULT_VARIABLE status
                OUTPUT_VARIABLE out
                ERROR_VARIABLE err)

set(problems "")
if(NOT status STREQUAL "${EXIT}")
  string(APPEND problems "exit status '${status}', expected ${EXIT}\n")
endif()
if(DEFINED STDOUT AND NOT out MATCHES "${STDOUT}")
  string(APPEND problems "stdout does not match '${STDOUT}'\n")
endif()
if(DEFINED STDERR AND NOT err MATCHES "${STDERR}")
  string(APPEND problems "stderr does not match '${STDERR}'\n")
endif()
if(QUIET AND NOT err STREQUAL "")
  string(APPEND problems "stderr is not empty\n")
endif()

if(problems)
  message(FATAL_ERROR "${PROGRAM} ${ARG}\n${problems}--- stdout:\n${out}--- stderr:\n${err}")
endif()
