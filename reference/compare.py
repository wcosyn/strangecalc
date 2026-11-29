#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Run one reference case with a strangeCalculator binary and compare with reference/data/<id>.txt.

usage: compare.py <strangeCalculator> <id> [--rtol 1e-6] [--atol 1e-12] [--report]

Header lines must match exactly; numeric cells must agree within rtol/atol.
Exit code 0 = match, 1 = mismatch, 2 = could not run.
"""
import argparse, math, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))

def load_args(case):
    with open(os.path.join(HERE, "manifest.tsv")) as f:
        for line in f:
            cid, rc, nlines, args = line.rstrip("\n").split("\t", 3)
            if cid == case:
                return args.split()
    raise SystemExit(f"unknown case {case}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary"); ap.add_argument("case")
    ap.add_argument("--rtol", type=float, default=1e-6)
    ap.add_argument("--atol", type=float, default=1e-12)
    ap.add_argument("--report", action="store_true", help="print max relative deviation")
    o = ap.parse_args()

    with open(os.path.join(HERE, "data", o.case + ".txt")) as f:
        ref = f.read().splitlines()
    p = subprocess.run([o.binary] + load_args(o.case), capture_output=True, text=True, timeout=1800)
    new = p.stdout.splitlines()
    if not new:
        print("no output; stderr:", p.stderr[-500:]); return 2
    if len(new) != len(ref):
        print(f"{o.case}: {len(new)} lines, reference has {len(ref)}"); return 1

    worst = 0.0; bad = 0
    for i, (a, b) in enumerate(zip(new, ref)):
        ta, tb = a.split(), b.split()
        if i < 3:                      # headers and units
            if ta != tb:
                print(f"{o.case}: header line {i} differs:\n  new: {a}\n  ref: {b}"); return 1
            continue
        if len(ta) != len(tb):
            print(f"{o.case}: line {i} has {len(ta)} cells, reference {len(tb)}"); return 1
        for j, (x, y) in enumerate(zip(ta, tb)):
            x, y = float(x), float(y)
            d = abs(x - y); scale = max(abs(x), abs(y))
            if scale > 0: worst = max(worst, d / scale if d > o.atol else 0.0)
            if not (d <= o.atol + o.rtol * scale or (math.isnan(x) and math.isnan(y))):
                bad += 1
                if bad <= 5: print(f"{o.case}: line {i} col {j}: new {x!r} ref {y!r}")
    if o.report: print(f"{o.case}: max rel dev {worst:.2e}")
    if bad: print(f"{o.case}: {bad} cells outside tolerance"); return 1
    return 0

if __name__ == "__main__":
    sys.exit(main())
