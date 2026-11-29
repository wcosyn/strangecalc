# SPDX-License-Identifier: GPL-2.0-or-later
# Python extension module strangecalc._core (needs the ROOT-free build)
if(STRANGECALC_WITH_ROOT)
  message(FATAL_ERROR "The Python module needs -DSTRANGECALC_WITH_ROOT=OFF")
endif()
find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 CONFIG REQUIRED)

set(SITE ${CMAKE_SOURCE_DIR}/website/strangecalc-site)
pybind11_add_module(_core src/_core.cpp
  ${SITE}/StrangeCalculator.cpp ${SITE}/KinematicVariable.cpp
  ${SITE}/Observable_.cpp ${SITE}/Util.cpp)
target_include_directories(_core PRIVATE ${SITE} ${CMAKE_SOURCE_DIR}/core)
target_link_libraries(_core PRIVATE Strangecalc::Strangecalc)
set_target_properties(_core PROPERTIES INSTALL_RPATH "$ORIGIN")

install(TARGETS _core DESTINATION strangecalc COMPONENT python)
install(DIRECTORY ${CMAKE_SOURCE_DIR}/strangecalc-wrapper/share/models
                  ${CMAKE_SOURCE_DIR}/strangecalc-wrapper/share/data
        DESTINATION strangecalc/share COMPONENT python
        PATTERN "*.cpp" EXCLUDE PATTERN "*.c" EXCLUDE PATTERN "*.root" EXCLUDE)
