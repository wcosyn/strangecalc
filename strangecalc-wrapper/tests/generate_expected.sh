#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Regenerate tests/expected/ from the ORIGINAL 2014 libStrangecalc on the server disk image.
#
# The stored *_ok files in setup_files/ are stale (they no longer match the committed data and
# model files; the original binaries give different numbers, too), so the CTest ports compare
# against the output of the original library instead. The test programs are compiled with the
# image's own g++ 4.7 against its libStrangecalc-10.3, in a bubblewrap sandbox (no root needed).
#
#   usage: tests/generate_expected.sh [IMAGE_MOUNT]    (default /run/media/$USER/disk)
#
# After regenerating, the patches in expected-patches/ are applied: they record where the 2014 library was wrong and was
# deliberately fixed (see expected-patches/README.md).
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
IMG=${1:-/run/media/$USER/disk}
OUT=$HERE/expected
SHARE=$(cd "$HERE/.." && pwd)/share
WORK=$(mktemp -d); trap 'rm -rf "$WORK"' EXIT
command -v bwrap >/dev/null || { echo "bwrap missing" >&2; exit 1; }
gcc -shared -fPIC -O1 -o "$WORK/unbuf.so" "$HERE/../../reference/tools/unbuf.c"
mkdir -p "$OUT"; rm -f "$OUT"/*

cat > "$WORK/inner.sh" <<'INNER'
set -u
cd /tmp
ROOTCFG=/usr/local/root/bin/root-config
for p in testTStrangeCalc.cc Lagrangian_test.cpp Observable_test.cpp GaugeInvariance_test.cpp; do
  g++ -O1 -w -I/usr/local/StrangCalc/include/strangecalc-wrapper $($ROOTCFG --cflags) \
      /tmp/run/tests/setup_files/$p -o /tmp/${p%.*} -L/usr/local/StrangCalc/lib -lStrangecalc-10.3 \
      $($ROOTCFG --glibs) -lMathMore -lgsl -lgslcblas || { echo "compile of $p failed"; exit 1; }
done
export LD_PRELOAD=/tmp/unbuf.so
# run <name> <program> [args...]: stdin from /dev/null unless STDIN is set
run() { name=$1; shift; mkdir -p /tmp/run/tests/$name; cd /tmp/run/tests/$name
        "$@" < "${STDIN:-/dev/null}" > /tmp/out/$name.out 2> /tmp/out/$name.err || true; cd /tmp; }
for iso in 1 11 2+3 6; do run test_iso$iso /tmp/testTStrangeCalc ../setup_files/fit_specification_test_iso$iso; done
run Lagrangian      /tmp/Lagrangian_test
run Lagrangian_gic  /tmp/Lagrangian_test gic
run Lagrangian_cgln /tmp/Lagrangian_test cgln
run Observables     /tmp/Observable_test
for v in consistent lorentz lorentz_gaussian n varcutoff1 varcutoff2 y; do
  name=GaugeInvariance_$v; mkdir -p /tmp/run/tests/$name; cd /tmp/run/tests/$name; : > /tmp/out/$name.out; : > /tmp/out/$name.err
  for k in D E H I M N T B; do
    echo "Checking class$k" >> /tmp/out/$name.out
    /tmp/GaugeInvariance_test ../setup_files/class$k/fit_specification 1 $v 2>> /tmp/out/$name.err | tail -n138 >> /tmp/out/$name.out || true
  done; cd /tmp
done
# chi squared through the interactive program
mkdir -p /tmp/run/tests/strangecalc_chisquared/output/photo/iso.1; cd /tmp/run/tests/strangecalc_chisquared
/usr/local/StrangCalc/bin/strangecalc < /tmp/chisquared_input.dat 2> /tmp/out/strangecalc_chisquared.err | grep "chi squared for" > /tmp/out/strangecalc_chisquared.out || true
INNER

# same input as the old strangecalc_chisquared.test (paths relative to the test directory)
printf '../setup_files/\n./output/\n../../share/data/\ns\n1\n112,115,116,117,207,209\n1\nr\ns\ng\ns\ny\ng\nn\n1\n1\n' > "$WORK/chisquared_input.dat"

bwrap --ro-bind "$IMG" / --proc /proc --dev /dev --tmpfs /tmp --unshare-net \
  --ro-bind "$HERE/setup_files" /tmp/run/tests/setup_files --ro-bind "$SHARE" /tmp/run/share \
  --ro-bind "$WORK/unbuf.so" /tmp/unbuf.so --ro-bind "$WORK/chisquared_input.dat" /tmp/chisquared_input.dat \
  --ro-bind "$WORK/inner.sh" /tmp/inner.sh --bind "$OUT" /tmp/out \
  bash /tmp/inner.sh
# drop empty stderr files and ROOT library-loading noise
for f in "$OUT"/*.err; do grep -v 'TClassTable::Add' "$f" > "$f.tmp" || true; mv "$f.tmp" "$f"; [ -s "$f" ] || rm -f "$f"; done
# re-apply the deliberate deviations from the 2014 library
for p in "$HERE"/expected-patches/*.patch; do (cd "$OUT" && patch -s -p1 < "$p"); done
ls "$OUT" | wc -l
