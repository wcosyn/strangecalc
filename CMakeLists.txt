cmake_minimum_required(VERSION 3.20)
project(GhentExclusive LANGUAGES CXX)

# libStrangecalc, strangecalc, strangeweb and the tests
add_subdirectory(strangecalc-wrapper)

# strangeCalculator: the command line program the web calculator calls
add_subdirectory(website/strangecalc-site)

# Regression tests against reference/ (outputs of the original 2014 binary)
if(STRANGECALC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(reference)
endif()
