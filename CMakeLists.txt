# SPDX-License-Identifier: GPL-2.0-or-later
cmake_minimum_required(VERSION 3.20)
project(strangecalc LANGUAGES CXX)

include(GNUInstallDirs)
option(STRANGECALC_STATIC "Static library and fully static executables (ROOT-free build only)" OFF)
if(STRANGECALC_STATIC)
  set(CMAKE_SKIP_INSTALL_RPATH ON)   # static executables have no dynamic section to patch
endif()
# installed programs find libStrangecalc (and ROOT) without LD_LIBRARY_PATH
set(CMAKE_INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

# libStrangecalc, strangecalc, strangeweb and the tests
add_subdirectory(strangecalc-wrapper)

# The fit driver (`strangecalc` program) lives in fitting/, which only the strangecalc-full repository contains; hence the EXISTS check.
option(STRANGECALC_WITH_FITTING "Build the fit driver in fitting/ (chi-squared and fitting program)" ON)
if(STRANGECALC_WITH_FITTING AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/fitting/CMakeLists.txt)
  add_subdirectory(fitting)
endif()

# strangeCalculator: the command line program the web calculator calls
add_subdirectory(website/strangecalc-site)

# Python module (pip install .); needs pybind11 and the ROOT-free build
option(STRANGECALC_BUILD_PYTHON "Build the strangecalc Python extension module" OFF)
option(STRANGECALC_BUILD_WASM "Build the WebAssembly module (needs Emscripten)" OFF)
if(STRANGECALC_BUILD_PYTHON)
  add_subdirectory(python)
endif()
if(STRANGECALC_BUILD_WASM)
  add_subdirectory(wasm)
endif()

# Regression tests against reference/ (outputs of the original 2014 binary)
if(STRANGECALC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(reference)
endif()
