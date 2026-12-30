# Builds, tests and installs the C++ version of MOLE:
#
#   cmake -S . -B build
#   cmake --build build -j 4
#   ctest --test-dir build
#   cmake --install build
#
# The README lists the options.

cmake_minimum_required(VERSION 3.20...4.2)

# The Makefiles, the other way to build MOLE, live in the source folders, and
# a build there would overwrite them
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_CURRENT_BINARY_DIR)
  message(FATAL_ERROR
    "Build MOLE in a folder of its own:\n"
    "  cmake -S . -B build\n"
    "This attempt left CMakeCache.txt and CMakeFiles behind: delete them.")
endif()

project(MOLE
  VERSION 3.3
  DESCRIPTION "Mimetic Operators Library Enhanced"
  HOMEPAGE_URL "https://github.com/jcorbino/mole"
  LANGUAGES CXX)

# Inside another project (add_subdirectory, FetchContent) only the library is
# built, unless that project asks for more. CMake 3.21 and later set
# MOLE_IS_TOP_LEVEL themselves
if(NOT DEFINED MOLE_IS_TOP_LEVEL)
  string(COMPARE EQUAL "${CMAKE_SOURCE_DIR}" "${PROJECT_SOURCE_DIR}"
    MOLE_IS_TOP_LEVEL)
endif()

option(MOLE_BUILD_TESTS "Build the tests of MOLE" ${MOLE_IS_TOP_LEVEL})
option(MOLE_BUILD_EXAMPLES "Build the examples of MOLE" ${MOLE_IS_TOP_LEVEL})
option(MOLE_INSTALL "Make cmake --install install MOLE" ${MOLE_IS_TOP_LEVEL})
option(MOLE_USE_EIGEN "Solve sparse systems with Eigen and not with SuperLU" OFF)

# An optimized build, unless another kind is asked for
if(MOLE_IS_TOP_LEVEL AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING
    "Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
endif()

include(GNUInstallDirs)

# Armadillo, as a target: CMake's module for it only sets variables. It comes
# with the libraries that Armadillo was installed with (BLAS, LAPACK, SuperLU)
find_package(Armadillo QUIET)
if(NOT Armadillo_FOUND)
  message(FATAL_ERROR
    "Armadillo was not found. Install it first: the README has the command "
    "for each system. If it is installed in a folder of its own, add\n"
    "  -DCMAKE_PREFIX_PATH=<that folder>")
endif()
message(STATUS
  "Found Armadillo ${ARMADILLO_VERSION_STRING}: ${ARMADILLO_INCLUDE_DIRS}")

# What this Armadillo was configured with
set(MOLE_SUPERLU "")
set(MOLE_WRAPPER "")
foreach(MOLE_DIR IN LISTS ARMADILLO_INCLUDE_DIRS)
  if(EXISTS "${MOLE_DIR}/armadillo_bits/config.hpp")
    file(STRINGS "${MOLE_DIR}/armadillo_bits/config.hpp" MOLE_SUPERLU
      REGEX "^[ \t]*#define ARMA_USE_SUPERLU")
    file(STRINGS "${MOLE_DIR}/armadillo_bits/config.hpp" MOLE_WRAPPER
      REGEX "^[ \t]*#define ARMA_USE_WRAPPER")
  endif()
endforeach()

# An Armadillo that is used from the folder of its sources, as the README had
# it up to version 3.1, has no wrapper library: a program links what Armadillo
# calls. CMake's module adds BLAS and LAPACK and leaves out SuperLU, which goes
# first, for the linker to find in BLAS what a static SuperLU calls
set(MOLE_ARMADILLO_LIBRARIES ${ARMADILLO_LIBRARIES})
set(MOLE_LINK_SUPERLU OFF)
if(MOLE_SUPERLU AND NOT MOLE_WRAPPER)
  find_library(MOLE_SUPERLU_LIBRARY NAMES superlu)
  if(MOLE_SUPERLU_LIBRARY)
    set(MOLE_LINK_SUPERLU ON)
    list(PREPEND MOLE_ARMADILLO_LIBRARIES "${MOLE_SUPERLU_LIBRARY}")
  elseif(NOT MOLE_USE_EIGEN AND (MOLE_BUILD_TESTS OR MOLE_BUILD_EXAMPLES))
    message(WARNING
      "This Armadillo uses SuperLU, which was not found: the tests and the "
      "examples that solve a sparse system will not link. Install SuperLU, "
      "or say where it is with -DMOLE_SUPERLU_LIBRARY=<file>.")
  endif()
endif()

add_library(MOLE::Armadillo INTERFACE IMPORTED GLOBAL)
set_target_properties(MOLE::Armadillo PROPERTIES
  INTERFACE_INCLUDE_DIRECTORIES "${ARMADILLO_INCLUDE_DIRS}"
  INTERFACE_LINK_LIBRARIES "${MOLE_ARMADILLO_LIBRARIES}")

# The Makefiles compile with OpenMP, which Armadillo then uses. Here it is
# used when the compiler has it: Apple's does not
find_package(OpenMP QUIET COMPONENTS CXX)
if(OpenMP_CXX_FOUND)
  message(STATUS "MOLE is built with OpenMP")
else()
  message(STATUS
    "MOLE is built without OpenMP: the compiler does not have it")
endif()

# Programs that use MOLE, its tests and its examples among them, solve their
# sparse systems with SuperLU, through Armadillo. Some systems package
# Armadillo without it (Debian 13, Fedora 45, Homebrew): Eigen then takes its
# place, if it is installed
set(MOLE_EIGEN ${MOLE_USE_EIGEN})
if(MOLE_EIGEN)
  find_package(Eigen3 REQUIRED NO_MODULE)
elseif(NOT MOLE_SUPERLU)
  find_package(Eigen3 QUIET NO_MODULE)
  if(Eigen3_FOUND)
    message(STATUS
      "This Armadillo was installed without SuperLU: MOLE solves with Eigen")
    set(MOLE_EIGEN ON)
  elseif(MOLE_BUILD_TESTS OR MOLE_BUILD_EXAMPLES)
    message(WARNING
      "This Armadillo was installed without SuperLU, and Eigen was not "
      "found: the tests and the examples that solve a sparse system will "
      "stop with an error. Install Eigen, or SuperLU and then Armadillo "
      "again.")
  endif()
endif()

add_subdirectory(mole_C++)

if(MOLE_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests_C++)
endif()

if(MOLE_BUILD_EXAMPLES)
  add_subdirectory(examples_C++)
endif()
