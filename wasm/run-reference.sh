#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Replay every reference case with the WebAssembly build under Node and compare with the 2014 binary's output.
# Run in the emscripten/emsdk container:  bash /src/wasm/run-reference.sh [pattern]
set -u
JS=$(find /work/build -name strangeCalculator.js | head -1)
cat > /work/sc-wasm <<EOF
#!/bin/bash
exec node $JS "\$@"
EOF
chmod +x /work/sc-wasm
export STRANGECALC_DATA=/src/strangecalc-wrapper/share
pass=0; fail=0
for id in $(cut -f1 /src/reference/manifest.tsv | grep -E "${1:-.}"); do
  if python3 -I /src/reference/compare.py /work/sc-wasm "$id" --rtol 1e-3 --atol 1e-10 >/work/ref-$id.log 2>&1; then pass=$((pass+1)); else fail=$((fail+1)); echo "FAIL $id: $(head -c 200 /work/ref-$id.log)"; fi
done
echo "reference cases: $pass passed, $fail failed"
