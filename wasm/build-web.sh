#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Build the WebAssembly module (strangecalc.js, .wasm and .data) with Emscripten. Run in the emscripten/emsdk container after
# build-gsl.sh:  docker run --rm -u $(id -u):$(id -g) -v $PWD:/src -v $PWD/wasm/work:/work -e HOME=/tmp emscripten/emsdk bash /src/wasm/build-web.sh
#
# The model files and the 21 experimental-data files that initialising any model opens (wasm/list-data-files.py lists them;
# the library loads the datasets a model was fitted to, and leaving them out changes some results by about 1e-3) are packed
# into strangecalc.data and mounted at /share.
set -euo pipefail
rm -rf /work/web-share && mkdir -p /work/web-share/data
cp -r /src/strangecalc-wrapper/share/models /work/web-share/models
while IFS= read -r f; do
  mkdir -p "/work/web-share/data/$(dirname "$f")"
  cp "/src/strangecalc-wrapper/share/data/$f" "/work/web-share/data/$f"
done < /src/wasm/data-files.txt
emcmake cmake -S /src -B /work/build-web -DSTRANGECALC_WITH_ROOT=OFF -DSTRANGECALC_WITH_FITTING=OFF -DSTRANGECALC_BUILD_TESTS=OFF -DSTRANGECALC_STATIC_LIBRARY=ON \
  -DSTRANGECALC_BUILD_WASM=ON -DSTRANGECALC_WASM_SHARE=/work/web-share -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_FIND_ROOT_PATH=/work/gsl-wasm -DGSL_ROOT_DIR=/work/gsl-wasm >/work/web-configure.log 2>&1 \
  || { tail -30 /work/web-configure.log; exit 1; }
emmake cmake --build /work/build-web --target strangecalc_wasm -j"$(nproc)" 2>&1 | tail -3
ls -la /work/build-web/wasm/strangecalc.*
