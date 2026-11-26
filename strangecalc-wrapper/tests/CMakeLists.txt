# Test programs (formerly tests/setup_files/Makefile.am check_PROGRAMS)
set(SETUP ${CMAKE_CURRENT_SOURCE_DIR}/setup_files)
set(TEST_PROGRAMS Lagrangian_test CGLN_test GaugeInvariance_test Speed_test CCBoundaries Observable_test BoundedPath_test)
# these two test ROOT file I/O of the models
if(STRANGECALC_WITH_ROOT)
  list(APPEND TEST_PROGRAMS TStrangeModel_test CreateTStrangeModel)
endif()
foreach(prog ${TEST_PROGRAMS})
  add_executable(${prog} setup_files/${prog}.cpp)
  target_link_libraries(${prog} PRIVATE Strangecalc)
endforeach()
add_executable(testTStrangeCalc setup_files/testTStrangeCalc.cc)
target_link_libraries(testTStrangeCalc PRIVATE Strangecalc)

# unit test of the folder limits (exit code 0 = pass)
add_test(NAME wrapper/BoundedPath COMMAND BoundedPath_test)
set_tests_properties(wrapper/BoundedPath PROPERTIES LABELS "wrapper")

# pionHighE_test.cpp is NOT built: it calls nucleonEMFF() and pionFF(), which exist nowhere in the
# library (also not in the original server sources), so it could never compile.

# ---- CTest ports of the old tests/*.test shell scripts
# Expected outputs in expected/ come from the ORIGINAL library (see generate_expected.sh); the old
# setup_files/*_ok files are stale and unused. ---------------------------------------
# The fit_specification files in setup_files use paths relative to the old tests/testSubDir
# ("../setup_files/", "../../share/data/"), so every test runs in <tests-run>/tests/<name>/ next to
# symlinks to setup_files and share.
find_package(Python3 REQUIRED COMPONENTS Interpreter)
set(RUNROOT ${CMAKE_CURRENT_BINARY_DIR}/run)
file(MAKE_DIRECTORY ${RUNROOT}/tests)
file(CREATE_LINK ${SETUP} ${RUNROOT}/tests/setup_files SYMBOLIC)
file(CREATE_LINK ${CMAKE_SOURCE_DIR}/strangecalc-wrapper/share ${RUNROOT}/share SYMBOLIC)

function(strangecalc_test name)
  cmake_parse_arguments(T "" "PROG;STDIN;GREP;TAIL;RTOL" "ARGS;LOOP" ${ARGN})
  set(workdir ${RUNROOT}/tests/${name})
  file(MAKE_DIRECTORY ${workdir})
  set(cmd ${Python3_EXECUTABLE} -I ${CMAKE_CURRENT_SOURCE_DIR}/run_test.py
          --workdir ${workdir} --prog $<TARGET_FILE:${T_PROG}>
          --ok ${CMAKE_CURRENT_SOURCE_DIR}/expected/${name}.out)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/expected/${name}.err)
    list(APPEND cmd --errok ${CMAKE_CURRENT_SOURCE_DIR}/expected/${name}.err)
  endif()
  if(T_STDIN)
    list(APPEND cmd --stdin ${T_STDIN})
  endif()
  if(T_GREP)
    list(APPEND cmd --grep ${T_GREP})
  endif()
  if(T_RTOL)
    list(APPEND cmd --rtol ${T_RTOL})
  endif()
  if(T_TAIL)
    list(APPEND cmd --tail ${T_TAIL})
  endif()
  if(T_LOOP)
    list(APPEND cmd --loop ${T_LOOP})
  endif()
    # "--" ends the --loop list, so the program arguments are not swallowed by it
  list(APPEND cmd -- ${T_ARGS})
  add_test(NAME wrapper/${name} COMMAND ${cmd})
  set_tests_properties(wrapper/${name} PROPERTIES LABELS "wrapper"
    ENVIRONMENT "STRANGECALC_DATA=${CMAKE_SOURCE_DIR}/strangecalc-wrapper/share")
endfunction()

foreach(iso 1 11 2+3 6)
  strangecalc_test(test_iso${iso} PROG testTStrangeCalc
    ARGS ../setup_files/fit_specification_test_iso${iso})
endforeach()

strangecalc_test(Lagrangian      PROG Lagrangian_test)
strangecalc_test(Lagrangian_gic  PROG Lagrangian_test ARGS gic)
strangecalc_test(Lagrangian_cgln PROG Lagrangian_test ARGS cgln)
strangecalc_test(Observables     PROG Observable_test)

foreach(variant consistent lorentz lorentz_gaussian n varcutoff1 varcutoff2 y)
  strangecalc_test(GaugeInvariance_${variant} PROG GaugeInvariance_test TAIL 138 RTOL 1e-6
    LOOP D E H I M N T B ARGS ../setup_files/class{}/fit_specification 1 ${variant})
endforeach()

# chi squared of the iso-1 set of coupling constants, driven through the interactive strangecalc program
file(MAKE_DIRECTORY ${RUNROOT}/tests/strangecalc_chisquared/output/photo/iso.1)
file(WRITE ${RUNROOT}/chisquared_input.dat
"../setup_files/
./output/
../../share/data/
s
1
112,115,116,117,207,209
1
r
s
g
s
y
g
n
1
1
")
strangecalc_test(strangecalc_chisquared PROG strangecalc_cli
  STDIN ${RUNROOT}/chisquared_input.dat GREP "chi squared for")
