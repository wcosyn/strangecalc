# SPDX-License-Identifier: GPL-2.0-or-later
# Regression tests: every case in manifest.tsv is re-run with the freshly built strangeCalculator
# and compared with the output of the original 2014 binary (data/<id>.txt).
# The tables are printed with 5 significant digits, so 1e-3 relative is far above rounding noise
# (observed worst case: 1.3e-4) but well below any physical change.
find_package(Python3 REQUIRED COMPONENTS Interpreter)
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/manifest.tsv" REFERENCE_CASES)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/manifest.tsv")
foreach(line IN LISTS REFERENCE_CASES)
  string(REGEX MATCH "^[^\t]+" case "${line}")
  add_test(NAME reference/${case}
    COMMAND ${Python3_EXECUTABLE} -I ${CMAKE_CURRENT_SOURCE_DIR}/compare.py
            $<TARGET_FILE:strangeCalculator> ${case} --rtol 1e-3 --atol 1e-10)
  set_tests_properties(reference/${case} PROPERTIES
    LABELS "regression" ENVIRONMENT "STRANGECALC_DATA=${CMAKE_SOURCE_DIR}/strangecalc-wrapper/share")
endforeach()
