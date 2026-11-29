#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Build the Python module with AddressSanitizer and UBSan and run the Python test suite under it (all model channels, all 155
# dataset importers, the 107 reference cases). Any report aborts the run. Needs pybind11, numpy and pytest in $PYTHON.
#
#   tools/run-sanitizers.sh                 # PYTHON=python3 by default
#   PYTHON=.venv/bin/python tools/run-sanitizers.sh
#
# Found so far with this recipe: a stack buffer overflow in the Regge-phase reader of the VR-2014 setup (char phases[3]).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
PY=$(command -v "${PYTHON:-python3}")
BUILD=${BUILD_DIR:-$ROOT/build-sanitizers}
FLAGS="-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer"

cmake -S "$ROOT" -B "$BUILD" -DPython_EXECUTABLE="$PY" -Dpybind11_DIR="$("$PY" -c 'import pybind11; print(pybind11.get_cmake_dir())')" \
  -DSTRANGECALC_WITH_ROOT=OFF -DSTRANGECALC_BUILD_PYTHON=ON -DSTRANGECALC_STATIC_LIBRARY=ON -DSTRANGECALC_BUILD_TESTS=OFF \
  -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_FLAGS="$FLAGS" \
  -DCMAKE_SHARED_LINKER_FLAGS="-fsanitize=address,undefined" -DCMAKE_MODULE_LINKER_FLAGS="-fsanitize=address,undefined" >/dev/null
cmake --build "$BUILD" --target _core -j"$(nproc)"

# a copy of the Python package next to the sanitizer build of the extension module
PKG="$BUILD/pkg"
mkdir -p "$PKG"
cp -r "$ROOT/python/strangecalc" "$PKG/"
cp "$BUILD"/python/_core*.so "$PKG/strangecalc/"

cd "$(mktemp -d)"
export PYTHONPATH="$PKG" STRANGECALC_DATA="$ROOT/strangecalc-wrapper/share"
export LD_PRELOAD="$(gcc -print-file-name=libasan.so) $(gcc -print-file-name=libubsan.so)"
export ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=print_stacktrace=1
"$PY" -c "import strangecalc._core as c, sys; sys.exit(0 if c.__file__.startswith('$PKG') else 'the tests would not use the sanitizer build (' + c.__file__ + '); an editable install of strangecalc shadows it, use a clean environment')"
"$PY" -m pytest "$ROOT/python/tests" -q -p no:cacheprovider --rootdir "$ROOT"
