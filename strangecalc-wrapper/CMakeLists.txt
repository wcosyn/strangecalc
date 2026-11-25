cmake_minimum_required(VERSION 3.20)
project(strangecalc-wrapper VERSION 10.3 LANGUAGES CXX)

include(GNUInstallDirs)

# ---- dependencies -------------------------------------------------------------------------
find_package(ROOT 6.26 REQUIRED COMPONENTS Core RIO Hist Tree Graf Gpad Matrix MathCore MathMore Physics Thread)
find_package(GSL REQUIRED)
if(NOT ROOT_mathmore_FOUND AND NOT TARGET ROOT::MathMore)
  message(FATAL_ERROR "ROOT was built without MathMore")
endif()

# ROOT 6 needs at least the C++ standard it was built with
set(CMAKE_CXX_STANDARD ${ROOT_CXX_STANDARD} CACHE STRING "C++ standard (must match ROOT)")
if(NOT CMAKE_CXX_STANDARD)
  set(CMAKE_CXX_STANDARD 17)
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# installed programs find libStrangecalc (and ROOT) without LD_LIBRARY_PATH
set(CMAKE_INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

set(STRANGECALC_SHARE_DIR "${CMAKE_INSTALL_FULL_DATADIR}/strangecalc-wrapper")
option(STRANGECALC_BUILD_TESTS "Build the test programs and register them with CTest" ON)

# ---- version.h ----------------------------------------------------------------------------
set(PACKAGE_VERSION "${PROJECT_VERSION}")
configure_file(src/version.h.in "${CMAKE_CURRENT_BINARY_DIR}/generated/version.h" @ONLY)

# ---- library ------------------------------------------------------------------------------
set(STRANGECALC_SOURCES
  FormFactor.cpp FourVectorHandle.cpp GammaStructure.cpp Lagrangian.cpp Matrix.cpp
  TMatrixElement.cpp TMatrixElementOld.cpp TMatrixElementCGLN.cpp
  TCalculateCGLNCoeff.cpp TCalculateCGLNMatrix.cpp TCalculateConsistentCoeff.cpp
  TCurrent.cpp TCalculateDiagram.cpp TensorRank2.cpp TensorRank3.cpp TensorRank4.cpp
  TCGLNDiagnostic.cpp BetaIncomplete.cpp numtoa.cpp fitting.cpp io_specific.cpp
  strange_func.cpp simanneal.cpp calcMatrixElement.cpp
  FormFactorParametrization.cpp FormFactorSpecification.cpp TStrangeCalc.cc
  TKinematics.cpp TStrangeModel.cpp TCalcInfo.cpp TDataset.cpp TMultiModel.cpp
  TGridded.cpp TAveragedObservable.cpp)
list(TRANSFORM STRANGECALC_SOURCES PREPEND "src/")

set(STRANGECALC_HEADERS
  Structures.h FormFactor.h FourVector.h FourVectorHandle.h GammaStructure.h Lagrangian.h
  Matrix.h TMatrixElement.h TCachemap.h TCalculateCGLNMatrix.h TCalculateCGLNCoeff.h
  TCalculateConsistentCoeff.h TCalculateDiagram.h TCurrent.h Tensor.h TensorRank2.h
  TensorRank3.h TensorRank4.h TMatrixElementOld.h TMatrixElementCGLN.h TCGLNDiagnostic.h
  BetaIncomplete.h numtoa.h fitting.h io_specific.h strange_func.h simanneal.h
  calcMatrixElement.h FormFactorParametrization.h FormFactorSpecification.h TStrangeCalc.h
  TKinematics.h TStrangeModel.h TCalcInfo.h TDataset.h TMultiModel.h TGridded.h
  TAveragedObservable.h strangecalc_path.h)
list(TRANSFORM STRANGECALC_HEADERS PREPEND "src/")

add_library(Strangecalc SHARED ${STRANGECALC_SOURCES})
add_library(Strangecalc::Strangecalc ALIAS Strangecalc)
set_target_properties(Strangecalc PROPERTIES
  VERSION ${PROJECT_VERSION} SOVERSION 10
  OUTPUT_NAME Strangecalc)
target_include_directories(Strangecalc PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/strangecalc-wrapper>)
target_compile_definitions(Strangecalc PRIVATE
  STRANGECALC_SHARE_DIR="${STRANGECALC_SHARE_DIR}")
target_link_libraries(Strangecalc PUBLIC
  ROOT::Core ROOT::RIO ROOT::Hist ROOT::Tree ROOT::Graf ROOT::Gpad ROOT::Matrix
  ROOT::MathCore ROOT::MathMore ROOT::Physics ROOT::Thread GSL::gsl GSL::gslcblas)

# ROOT dictionary (replaces the per-class rootcint invocations)
set(STRANGECALC_DICT_HEADERS
  TKinematics.h TStrangeModel.h TCalcInfo.h TDataset.h TMultiModel.h TGridded.h
  TAveragedObservable.h)
list(TRANSFORM STRANGECALC_DICT_HEADERS PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/src/")
ROOT_GENERATE_DICTIONARY(G__Strangecalc ${STRANGECALC_DICT_HEADERS}
  LINKDEF src/StrangecalcLinkDef.h
  MODULE Strangecalc)

# ---- command line programs ----------------------------------------------------------------
add_executable(strangecalc src/strangecalc.cpp)
target_link_libraries(strangecalc PRIVATE Strangecalc)

configure_file(strangeweb/strangeweb.cpp.in "${CMAKE_CURRENT_BINARY_DIR}/generated/strangeweb.cpp" @ONLY)
add_executable(strangeweb "${CMAKE_CURRENT_BINARY_DIR}/generated/strangeweb.cpp")
target_link_libraries(strangeweb PRIVATE Strangecalc)

# ---- install ------------------------------------------------------------------------------
install(TARGETS Strangecalc strangecalc strangeweb
  EXPORT StrangecalcTargets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES ${STRANGECALC_HEADERS} "${CMAKE_CURRENT_BINARY_DIR}/generated/version.h"
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/strangecalc-wrapper)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/libStrangecalc_rdict.pcm"
              "${CMAKE_CURRENT_BINARY_DIR}/libStrangecalc.rootmap"
  DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY share/models share/data
  DESTINATION ${CMAKE_INSTALL_DATADIR}/strangecalc-wrapper)
install(EXPORT StrangecalcTargets NAMESPACE Strangecalc::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Strangecalc)

# ---- tests --------------------------------------------------------------------------------
if(STRANGECALC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
