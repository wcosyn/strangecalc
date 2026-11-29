#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Run a command in the pinned Emscripten container with the repository at /src and wasm/work at /work.
#   wasm/emsdk.sh bash /src/wasm/build-gsl.sh
#   wasm/emsdk.sh node /src/wasm/test/node-test.mjs /work/build-web/wasm/strangecalc.js /work/vectors.json
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
IMAGE=${EMSDK_IMAGE:-emscripten/emsdk:7.0.1}
mkdir -p "$ROOT/wasm/work"
exec docker run --rm -u "$(id -u):$(id -g)" -v "$ROOT:/src" -v "$ROOT/wasm/work:/work" -e HOME=/tmp "$IMAGE" "$@"
