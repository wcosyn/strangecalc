# SPDX-License-Identifier: GPL-2.0-or-later
cmake_minimum_required(VERSION 3.20)
project(strangecalc-wrapper VERSION 11.1 LANGUAGES CXX)

include(GNUInstallDirs)

# ---- options ------------------------------------------------------------------------------
option(STRANGECALC_WITH_ROOT
  "Build the ROOT layer (dictionary, TDataset/TGridded/TAveragedObservable, ROOT I/O, fitting). OFF builds the calculator without ROOT, needing only GSL" ON)
option(STRANGECALC_STATIC "Build a static library and fully static executables (ROOT-free build only)" OFF)
option(STRANGECALC_STATIC_LIBRARY "Build libStrangecalc as a static, position-independent library (used by the Python module)" OFF)
option(STRANGECALC_BUILD_TESTS "Build the test programs and register them with CTest" ON)
if(STRANGECALC_WITH_ROOT AND STRANGECALC_STATIC)
  message(FATAL_ERROR "STRANGECALC_STATIC needs -DSTRANGECALC_WITH_ROOT=OFF")
endif()

# ---- dependencies -------------------------------------------------------------------------
if(STRANGECALC_STATIC)
  # FindGSL always picks the shared libraries, so find the archives (package libgsl-dev) ourselves
  find_library(GSL_STATIC_LIBRARY NAMES libgsl.a REQUIRED)
  find_library(GSLCBLAS_STATIC_LIBRARY NAMES libgslcblas.a REQUIRED)
  find_path(GSL_STATIC_INCLUDE_DIR gsl/gsl_math.h REQUIRED)
  add_library(GSL::gslcblas STATIC IMPORTED)
  set_target_properties(GSL::gslcblas PROPERTIES IMPORTED_LOCATION "${GSLCBLAS_STATIC_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${GSL_STATIC_INCLUDE_DIR}")
  add_library(GSL::gsl STATIC IMPORTED)
  set_target_properties(GSL::gsl PROPERTIES IMPORTED_LOCATION "${GSL_STATIC_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${GSL_STATIC_INCLUDE_DIR}" INTERFACE_LINK_LIBRARIES "GSL::gslcblas;m")
else()
  find_package(GSL REQUIRED)
endif()
if(STRANGECALC_WITH_ROOT)
  find_package(ROOT 6.26 REQUIRED COMPONENTS Core RIO Hist Tree Graf Gpad Matrix MathCore MathMore Physics Thread)
  if(NOT ROOT_mathmore_FOUND AND NOT TARGET ROOT::MathMore)
    message(FATAL_ERROR "ROOT was built without MathMore")
  endif()
  # ROOT 6 needs at least the C++ standard it was built with
  set(CMAKE_CXX_STANDARD ${ROOT_CXX_STANDARD} CACHE STRING "C++ standard (must match ROOT)")
endif()
if(NOT CMAKE_CXX_STANDARD)
  set(CMAKE_CXX_STANDARD 17)
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(STRANGECALC_STATIC)
  set(CMAKE_SKIP_INSTALL_RPATH ON)   # static executables have no dynamic section to patch
endif()
# installed programs find libStrangecalc (and ROOT) without LD_LIBRARY_PATH
set(CMAKE_INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

set(STRANGECALC_SHARE_DIR "${CMAKE_INSTALL_FULL_DATADIR}/strangecalc-wrapper")

# ---- version.h ----------------------------------------------------------------------------
set(PACKAGE_VERSION "${PROJECT_VERSION}")
configure_file(src/version.h.in "${CMAKE_CURRENT_BINARY_DIR}/generated/version.h" @ONLY)

# ---- library ------------------------------------------------------------------------------
set(STRANGECALC_SOURCES
  FormFactor.cpp FourVectorHandle.cpp GammaStructure.cpp Lagrangian.cpp Matrix.cpp
  TMatrixElement.cpp TMatrixElementOld.cpp TMatrixElementCGLN.cpp
  TCalculateCGLNCoeff.cpp TCalculateCGLNMatrix.cpp TCalculateConsistentCoeff.cpp
  TCurrent.cpp TCalculateDiagram.cpp TensorRank2.cpp TensorRank3.cpp TensorRank4.cpp
  TCGLNDiagnostic.cpp BetaIncomplete.cpp numtoa.cpp observables.cpp dataset_import.cpp chisquared.cpp vertex.cpp io_specific.cpp
  strange_func.cpp calcMatrixElement.cpp
  FormFactorParametrization.cpp FormFactorSpecification.cpp TStrangeCalc.cc
  TKinematics.cpp TStrangeModel.cpp TCalcInfo.cpp)
# ROOT layer: experimental datasets (TTree), ROOT integrators, griddings. It lives in fitting/, which the minimal public
# repository does not contain; a ROOT build needs it, the ROOT-free calculator does not.
set(STRANGECALC_FITTING_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../fitting")
set(STRANGECALC_ROOT_SOURCES TDataset.cpp TGridded.cpp TAveragedObservable.cpp TMultiModel.cpp)
list(TRANSFORM STRANGECALC_SOURCES PREPEND "src/")
list(TRANSFORM STRANGECALC_ROOT_SOURCES PREPEND "${STRANGECALC_FITTING_DIR}/src/")
if(STRANGECALC_WITH_ROOT)
  if(NOT EXISTS "${STRANGECALC_FITTING_DIR}/src/TDataset.cpp")
    message(FATAL_ERROR "STRANGECALC_WITH_ROOT=ON needs the ROOT layer in fitting/ (not part of the minimal calculator repository)")
  endif()
  list(APPEND STRANGECALC_SOURCES ${STRANGECALC_ROOT_SOURCES})
else()
  list(APPEND STRANGECALC_SOURCES compat/TDataset.cpp)   # the data-folder part of TDataset
endif()

set(STRANGECALC_HEADERS
  Structures.h FormFactor.h FourVector.h FourVectorHandle.h GammaStructure.h Lagrangian.h
  Matrix.h TMatrixElement.h TCachemap.h TCalculateCGLNMatrix.h TCalculateCGLNCoeff.h
  TCalculateConsistentCoeff.h TCalculateDiagram.h TCurrent.h Tensor.h TensorRank2.h
  TensorRank3.h TensorRank4.h TMatrixElementOld.h TMatrixElementCGLN.h TCGLNDiagnostic.h
  BetaIncomplete.h numtoa.h fitting.h io_specific.h strange_func.h
  calcMatrixElement.h FormFactorParametrization.h FormFactorSpecification.h TStrangeCalc.h
  TKinematics.h TStrangeModel.h TCalcInfo.h strangecalc_path.h)
# ROOT layer headers (fitting/src), installed with the ROOT build
set(STRANGECALC_ROOT_HEADERS TDataset.h TMultiModel.h TGridded.h TAveragedObservable.h)
list(TRANSFORM STRANGECALC_ROOT_HEADERS PREPEND "${STRANGECALC_FITTING_DIR}/src/")
# ROOT-free build: stand-ins for the few ROOT types the calculator classes use
set(STRANGECALC_COMPAT_HEADERS Rtypes.h TObject.h TNamed.h TString.h TObjString.h TObjArray.h
  TBuffer.h TMath.h TGraph.h TDirectory.h TDataset.h)
list(TRANSFORM STRANGECALC_HEADERS PREPEND "src/")

if(STRANGECALC_STATIC OR STRANGECALC_STATIC_LIBRARY)
  add_library(Strangecalc STATIC ${STRANGECALC_SOURCES})
  set_target_properties(Strangecalc PROPERTIES POSITION_INDEPENDENT_CODE ON)
else()
  add_library(Strangecalc SHARED ${STRANGECALC_SOURCES})
  set_target_properties(Strangecalc PROPERTIES VERSION ${PROJECT_VERSION} SOVERSION 11)
endif()
add_library(Strangecalc::Strangecalc ALIAS Strangecalc)
set_target_properties(Strangecalc PROPERTIES OUTPUT_NAME Strangecalc)
target_include_directories(Strangecalc PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/strangecalc-wrapper>)
target_compile_definitions(Strangecalc PRIVATE
  STRANGECALC_SHARE_DIR="${STRANGECALC_SHARE_DIR}")
target_link_libraries(Strangecalc PUBLIC GSL::gsl GSL::gslcblas)

if(STRANGECALC_WITH_ROOT)
  # the ROOT layer's headers (TDataset.h, ...) are included by the calculator sources
  target_include_directories(Strangecalc PUBLIC $<BUILD_INTERFACE:${STRANGECALC_FITTING_DIR}/src>)
  target_link_libraries(Strangecalc PUBLIC
    ROOT::Core ROOT::RIO ROOT::Hist ROOT::Tree ROOT::Graf ROOT::Gpad ROOT::Matrix
    ROOT::MathCore ROOT::MathMore ROOT::Physics ROOT::Thread)

  # ROOT dictionary (replaces the per-class rootcint invocations)
  set(STRANGECALC_DICT_HEADERS TKinematics.h TStrangeModel.h TCalcInfo.h)
  list(TRANSFORM STRANGECALC_DICT_HEADERS PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/src/")
  ROOT_GENERATE_DICTIONARY(G__Strangecalc ${STRANGECALC_DICT_HEADERS} ${STRANGECALC_ROOT_HEADERS}
    LINKDEF ${STRANGECALC_FITTING_DIR}/src/StrangecalcLinkDef.h
    MODULE Strangecalc)
else()
  # No ROOT: the calculator classes see small stand-ins for TString, TNamed, ... (compat/)
  target_compile_definitions(Strangecalc PUBLIC STRANGECALC_NO_ROOT)
  # BEFORE: the stand-in TDataset.h must win over src/TDataset.h
  target_include_directories(Strangecalc BEFORE PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/compat>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/strangecalc-wrapper/compat>)
  if(STRANGECALC_STATIC)
    # fully static executables for scratch containers
    target_link_options(Strangecalc PUBLIC -static)
  endif()
endif()

# ---- command line programs ----------------------------------------------------------------
# The target must not differ from the library target "Strangecalc" only by case (Windows and macOS file systems
# are case-insensitive, and Visual Studio then sees a project depending on itself); the program keeps its name.
configure_file(strangeweb/strangeweb.cpp.in "${CMAKE_CURRENT_BINARY_DIR}/generated/strangeweb.cpp" @ONLY)
add_executable(strangeweb "${CMAKE_CURRENT_BINARY_DIR}/generated/strangeweb.cpp")
target_link_libraries(strangeweb PRIVATE Strangecalc)

# ---- install ------------------------------------------------------------------------------
install(TARGETS Strangecalc strangeweb
  EXPORT StrangecalcTargets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES ${STRANGECALC_HEADERS} "${CMAKE_CURRENT_BINARY_DIR}/generated/version.h"
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/strangecalc-wrapper)
if(STRANGECALC_WITH_ROOT)
  install(FILES ${STRANGECALC_ROOT_HEADERS} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/strangecalc-wrapper)
  install(FILES "${CMAKE_CURRENT_BINARY_DIR}/libStrangecalc_rdict.pcm"
                "${CMAKE_CURRENT_BINARY_DIR}/libStrangecalc.rootmap"
    DESTINATION ${CMAKE_INSTALL_LIBDIR})
else()
  list(TRANSFORM STRANGECALC_COMPAT_HEADERS PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/compat/")
  install(FILES ${STRANGECALC_COMPAT_HEADERS}
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/strangecalc-wrapper/compat)
endif()
install(DIRECTORY share/models share/data
  DESTINATION ${CMAKE_INSTALL_DATADIR}/strangecalc-wrapper)
install(EXPORT StrangecalcTargets NAMESPACE Strangecalc::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Strangecalc)

# ---- tests --------------------------------------------------------------------------------
if(STRANGECALC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
