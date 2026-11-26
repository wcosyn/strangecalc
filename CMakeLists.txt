cmake_minimum_required(VERSION 3.20)
project(GhentExclusive LANGUAGES CXX)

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
