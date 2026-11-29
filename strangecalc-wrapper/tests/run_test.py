#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Replacement for the autotools tests/*.test shell scripts.

Runs a test program in a scratch directory laid out like the old `tests/testSubDir`
(so the relative paths inside the fit_specification files resolve), then compares
stdout (and stderr) with the stored expectations. Numbers are compared with a relative
tolerance, everything else must match exactly.
"""
import argparse, math, os, re, subprocess, sys

ap = argparse.ArgumentParser()
ap.add_argument("--workdir", required=True)
ap.add_argument("--prog", required=True)
ap.add_argument("--stdin")
ap.add_argument("--ok", required=True, help="expected stdout")
ap.add_argument("--errok", help="expected stderr (default: empty)")
ap.add_argument("--grep", help="only compare stdout lines containing this text")
ap.add_argument("--tail", type=int, help="keep only the last N lines of each program run")
ap.add_argument("--loop", nargs="+", help="run once per item; {} in args is replaced; prints 'Checking class<item>'")
ap.add_argument("--rtol", type=float, default=1e-5)
ap.add_argument("--atol", type=float, default=1e-9)
ap.add_argument("--show", type=int, default=8)
ap.add_argument("args", nargs="*")
o = ap.parse_args()

NUMRE = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")

def split(line):
    """(text with numbers blanked out, list of the numbers on the line)"""
    return NUMRE.sub("#", line), [float(x) for x in NUMRE.findall(line)]

def strip_info(text):
    # "INFO in ..." messages are diagnostic chatter printed with printf(); where they land in the
    # stream depends on stdio buffering, so they are not compared.
    return "".join(l + "\n" for l in text.splitlines() if not l.startswith("INFO in "))

def diff(got, want, what):
    g, w = got.splitlines(), want.splitlines()
    bad = []
    if len(g) != len(w):
        bad.append(f"{what}: {len(g)} lines, expected {len(w)}")
    for i, (a, b) in enumerate(zip(g, w)):
        ta, na = split(a); tb, nb = split(b)
        ok = ta == tb and len(na) == len(nb) and all(
            abs(x - y) <= o.atol + o.rtol * max(abs(x), abs(y)) for x, y in zip(na, nb))
        if not ok:
            bad.append(f"{what} line {i+1}:\n    got:      {a}\n    expected: {b}")
    return bad

os.makedirs(o.workdir, exist_ok=True)
stdin = open(o.stdin).read() if o.stdin else None
out, err = "", ""
runs = o.loop if o.loop else [None]
for item in runs:
    args = [a.replace("{}", item) if item else a for a in o.args]
    p = subprocess.run([o.prog] + args, input=stdin, capture_output=True, text=True,
                       cwd=o.workdir, timeout=3600)
    so = p.stdout
    if o.tail: so = "\n".join(so.splitlines()[-o.tail:]) + "\n"
    if item: out += f"Checking class{item}\n"
    out += so; err += p.stderr
    if p.returncode != 0:
        print(f"program exited with {p.returncode}"); sys.stdout.write(p.stderr[-2000:]); sys.exit(1)

out = strip_info(out)
if o.grep:
    out = "".join(l + "\n" for l in out.splitlines() if o.grep in l)
bad = diff(out, strip_info(open(o.ok).read()), "stdout")
want_err = open(o.errok).read() if o.errok else ""
bad += diff(err, want_err, "stderr")
if bad:
    print(f"{len(bad)} difference(s); first {o.show}:")
    for b in bad[:o.show]: print("  " + b)
    sys.exit(1)
