# SPDX-License-Identifier: GPL-2.0-or-later
# strangeCalculator: command line calculator used by the web front-end.
# (replaces the one-line "compile" script)
add_executable(strangeCalculator
  main.cpp StrangeCalculator.cpp KinematicVariable.cpp Observable_.cpp Util.cpp)
target_link_libraries(strangeCalculator PRIVATE Strangecalc::Strangecalc)
install(TARGETS strangeCalculator RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
