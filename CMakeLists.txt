cmake_minimum_required(VERSION 3.16)
project(ICCING VERSION 1.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR
    "In-source builds are not supported. Use:\n"
    "  cmake -S . -B build\n"
    "  cmake --build build -j\n"
    "and remove the CMakeCache.txt and CMakeFiles/ just created here.")
endif()

#------------------------------------------------------------------------------
# Language level and build type
#------------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Optimised by default. Debug (-g -O0) reproduces the old Makefile build.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

option(ICCING_LTO "Enable link-time optimisation" OFF)
option(ICCING_WERROR "Treat compiler warnings as errors (CI turns this on)" OFF)
option(ICCING_BUILD_TESTS "Build the tests (run them with ctest)" OFF)
set(ICCING_SANITIZE "" CACHE STRING
    "Sanitizers to build with, for example address,undefined (the asan preset)")
set(ICCING_ARCH "" CACHE STRING
    "Value for -march (e.g. native). Empty uses the compiler default, which keeps results independent of the node type.")

#------------------------------------------------------------------------------
# Dependencies
#------------------------------------------------------------------------------
# gsl_spline2d / gsl_interp2d need GSL >= 2.0. Point CMake at a non-standard
# install with -DGSL_ROOT_DIR=<prefix> or CMAKE_PREFIX_PATH.
find_package(GSL 2.0 REQUIRED)
# OpenMP only sizes the Green's-function interpolation for several threads; nothing runs in
# parallel. Turn it off where the compiler has none (Apple Clang).
option(ICCING_OPENMP "Build with OpenMP" ON)
if(ICCING_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS CXX)
endif()

#------------------------------------------------------------------------------
# Compile settings shared by every ICCING target
#------------------------------------------------------------------------------
add_library(iccing_options INTERFACE)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # Falling off the end of a non-void function is undefined behaviour and
  # breaks optimised builds: make it a hard error.
  target_compile_options(iccing_options INTERFACE -Wall -Wextra -Werror=return-type
                         $<$<BOOL:${ICCING_WERROR}>:-Werror>)
  # No fused multiply-adds unless written: with them (ICCING_ARCH=native on a CPU with FMA)
  # results change in the last bits, e.g. y = -12 + 200*0.06 gives -4.4e-16 instead of 0
  target_compile_options(iccing_options INTERFACE -ffp-contract=off)
endif()
if(ICCING_ARCH)
  target_compile_options(iccing_options INTERFACE -march=${ICCING_ARCH})
endif()
if(ICCING_SANITIZE)
  # Stop at the first error, so that a test that triggers one fails
  target_compile_options(iccing_options INTERFACE -fsanitize=${ICCING_SANITIZE}
                         -fno-omit-frame-pointer -fno-sanitize-recover=all)
  target_link_options(iccing_options INTERFACE -fsanitize=${ICCING_SANITIZE})
endif()

#------------------------------------------------------------------------------
# Library and executable
#------------------------------------------------------------------------------
# Everything but main() is in iccing_core, so tests can link it.
add_library(iccing_core STATIC
  src/io.cpp
  src/event.cpp
  src/ecc.cpp
  src/splitting.cpp
  src/correlation.cpp
  src/greenfunction.cpp
  src/mask.cpp
  src/functions.cpp
  src/random.cpp
)
target_include_directories(iccing_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)

# version.cpp: the version and the git commit (--version, run_parameters<N>.dat), checked at
# every build
set(ICCING_VERSION_FILE ${CMAKE_CURRENT_BINARY_DIR}/generated/version.cpp)
add_custom_target(iccing_version
  COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR} -DOUTPUT=${ICCING_VERSION_FILE}
          -DVERSION=${PROJECT_VERSION} -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/IccingVersion.cmake
  BYPRODUCTS ${ICCING_VERSION_FILE}
  VERBATIM)
target_sources(iccing_core PRIVATE ${ICCING_VERSION_FILE})
add_dependencies(iccing_core iccing_version)
target_link_libraries(iccing_core
  PUBLIC GSL::gsl $<$<BOOL:${ICCING_OPENMP}>:OpenMP::OpenMP_CXX>
  PRIVATE iccing_options)

# Keep the conda/GSL library directories in the RPATH of the installed binary.
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

add_executable(iccing src/main.cpp)
target_link_libraries(iccing PRIVATE iccing_core iccing_options)

if(ICCING_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT _iccing_ipo_ok OUTPUT _iccing_ipo_msg LANGUAGES CXX)
  if(_iccing_ipo_ok)
    set_property(TARGET iccing_core iccing PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
  else()
    message(WARNING "ICCING_LTO requested but not supported: ${_iccing_ipo_msg}")
  endif()
endif()

#------------------------------------------------------------------------------
# Tests
#------------------------------------------------------------------------------
if(ICCING_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

#------------------------------------------------------------------------------
# Install
#------------------------------------------------------------------------------
include(GNUInstallDirs)
install(TARGETS iccing RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

message(STATUS "ICCING ${PROJECT_VERSION}: build type ${CMAKE_BUILD_TYPE}, "
               "GSL ${GSL_VERSION}, OpenMP ${ICCING_OPENMP} ${OpenMP_CXX_VERSION}, "
               "arch '${ICCING_ARCH}', LTO ${ICCING_LTO}, tests ${ICCING_BUILD_TESTS}")
