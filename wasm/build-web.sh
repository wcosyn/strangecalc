#!/bin/bash
# Browser build of strangeCalculator: an ES-module-less factory (createStrangeCalc) that runs in a page or worker.
# The model files are packed into strangeCalculator.data and mounted at /share/models.
set -euo pipefail
# models, plus the experimental-data files the kinematics code opens during a calculation: the 107 reference cases touch
# 21 small files, all in data/electro and data/photo/iso.3. Those folders are packed whole (about 100 kB compressed).
# TODO for the real build: load them lazily per channel, and find out why a calculation reads data files at all.
rm -rf /work/web-share && mkdir -p /work/web-share/data
cp -r /src/strangecalc-wrapper/share/models /work/web-share/models
cp -r /src/strangecalc-wrapper/share/data/electro /work/web-share/data/
mkdir -p /work/web-share/data/photo && cp -r /src/strangecalc-wrapper/share/data/photo/iso.3 /work/web-share/data/photo/
find /work/web-share -name '*.root' -delete
LINK="-sMODULARIZE=1 -sEXPORT_NAME=createStrangeCalc -sENVIRONMENT=web,worker -sALLOW_MEMORY_GROWTH=1 -sSTACK_SIZE=8388608 \
 -sEXIT_RUNTIME=1 -sINVOKE_RUN=0 -sEXPORTED_RUNTIME_METHODS=callMain,ENV,FS --preload-file /work/web-share/models@/share/models --preload-file /work/web-share/data@/share/data"
emcmake cmake -S /src -B /work/build-web -DSTRANGECALC_WITH_ROOT=OFF -DSTRANGECALC_BUILD_TESTS=OFF -DSTRANGECALC_STATIC_LIBRARY=ON \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_FIND_ROOT_PATH=/work/gsl-wasm -DGSL_ROOT_DIR=/work/gsl-wasm -DCMAKE_EXE_LINKER_FLAGS="$LINK" >/work/web-configure.log 2>&1 \
  || { tail -30 /work/web-configure.log; exit 1; }
emmake cmake --build /work/build-web --target strangeCalculator -j"$(nproc)" 2>&1 | tail -3
ls -la /work/build-web/website/strangecalc-site/strangeCalculator.*
