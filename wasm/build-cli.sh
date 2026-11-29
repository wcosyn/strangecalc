#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Build the ROOT-free strangeCalculator as WebAssembly (run in the emscripten/emsdk container after build-gsl.sh).
# Spike settings: NODERAWFS lets the program read the share/ directory from the host file system under Node.
set -euo pipefail
LINK="-sNODERAWFS=1 -sALLOW_MEMORY_GROWTH=1 -sEXIT_RUNTIME=1 -sSTACK_SIZE=8388608 -sENVIRONMENT=node"
emcmake cmake -S /src -B /work/build -DSTRANGECALC_WITH_ROOT=OFF -DSTRANGECALC_WITH_FITTING=OFF -DSTRANGECALC_BUILD_TESTS=OFF -DSTRANGECALC_STATIC_LIBRARY=ON -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_FIND_ROOT_PATH=/work/gsl-wasm -DGSL_ROOT_DIR=/work/gsl-wasm -DCMAKE_EXE_LINKER_FLAGS="$LINK" >/work/cli-configure.log 2>&1 \
  || { tail -30 /work/cli-configure.log; exit 1; }
emmake cmake --build /work/build --target strangeCalculator -j"$(nproc)" 2>&1 | tail -15
find /work/build -name 'strangeCalculator*' -exec ls -la {} \;
