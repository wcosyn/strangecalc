#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Build GSL as a static WebAssembly library with Emscripten. Run inside the emscripten/emsdk container:
#   docker run --rm -u $(id -u):$(id -g) -v $PWD:/src -v $PWD/wasm/work:/work emscripten/emsdk bash /src/wasm/build-gsl.sh
set -euo pipefail
GSL=2.8
cd /work
[ -f gsl-$GSL.tar.gz ] || wget -q https://ftp.gnu.org/gnu/gsl/gsl-$GSL.tar.gz
rm -rf gsl-$GSL && tar xf gsl-$GSL.tar.gz
cd gsl-$GSL
# -O2 and no FMA by construction (WebAssembly has none)
emconfigure ./configure --prefix=/work/gsl-wasm --disable-shared --enable-static CFLAGS="-O2" >/work/gsl-configure.log 2>&1
emmake make -j"$(nproc)" >/work/gsl-make.log 2>&1
emmake make install >/work/gsl-install.log 2>&1
ls -la /work/gsl-wasm/lib
