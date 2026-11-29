#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Does the library give the same answer regardless of what was computed before in the same process?

The C++ library keeps global and static state. This tool takes a set of cases (every model channel, several observables,
photo- and electroproduction), gets a baseline value for each in a FRESH interpreter, and then evaluates the same cases in one
process in several orders (repeat, forward, reverse, shuffled, with other models loaded in between) and reports every case
whose result changes.

usage: tools/order-dependence.py [--rtol 1e-12] [--quick]      (needs the strangecalc package)
"""
import argparse, json, os, random, subprocess, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--rtol", type=float, default=1e-12)
ap.add_argument("--quick", action="store_true", help="fewer cases")
opts = ap.parse_args()

CHILD = r"""
import json, sys, numpy as np, strangecalc as sc
from strangecalc import _core
ISO_DIR = {1: "1+4", 2: "2+6", 3: "3+5", 8: "8+10", 10: "8+10"}
def spec(name, iso):
    sub = "1" if name == "VR-2014" and iso == 1 else ISO_DIR[iso]
    return str(sc.model._share_dir() / "models" / name / f"iso{sub}" / "init" / "fit_specification")
def run(c, models):
    key = (c["model"], c["iso"])
    if key not in models: models[key] = _core.Model(spec(*key), c["iso"])
    a = lambda x: np.asarray([np.nan if v is None else v for v in x], float)
    return models[key].calculate(c["format"], a(c["v1"]), a(c["v2"]), a(c["v3"]), c["observable"], c["electro"], c["dsdomega"],
                                 c["elec_norm"], a(c["beam_energy"]), a(c["epsilon"])).tolist()
"""

def make_cases(quick):
    import strangecalc as sc
    cases = []
    wlab = [float(x) for x in np.linspace(1.0, 2.6, 9) * 1000]
    cos = [float(x) for x in np.linspace(-0.9, 0.9, 9)]
    obs_list = ("totcs", "diffcs", "P") if quick else ("totcs", "diffcs", "S", "P", "T", "C_x", "a1_R", "h2_I")
    for name, isos in sc.model.available_models().items():
        for iso in isos:
            for obs in obs_list:
                cases.append(dict(model=name, iso=iso, observable=obs, electro=False, format="wlab:costhkcm:qsquared", v1=wlab, v2=cos,
                                  v3=[0.0] * 9, dsdomega=True, elec_norm=0, beam_energy=[None] * 9, epsilon=[None] * 9))
    w = [float(x) for x in np.linspace(1.6, 2.3, 6) * 1000]
    cw = [float(x) for x in np.linspace(-0.8, 0.8, 6)]
    for name, iso in (("rpr-2011", 1), ("rpr-2007", 1), ("rpr-2007", 2), ("VR-2014", 8), ("VR-2014", 10)):
        for obs in ("diff_l", "diff_tl_unpol") + (() if quick else ("diff_t+l", "induced_pol_y")):
            cases.append(dict(model=name, iso=iso, observable=obs, electro=True, format="w:costhkcm:qsquared", v1=w, v2=cw, v3=[0.5e6] * 6,
                              dsdomega=True, elec_norm=0, beam_energy=[None] * 6, epsilon=[0.6] * 6))
    return cases

def child(code_tail, payload):
    r = subprocess.run([sys.executable, "-c", CHILD + code_tail], input=json.dumps(payload), capture_output=True, text=True, timeout=1800)
    if r.returncode != 0: sys.exit("child failed: " + r.stderr[-400:])
    return json.loads(r.stdout.strip().splitlines()[-1])

cases = make_cases(opts.quick)
print(f"{len(cases)} cases")

# baseline: every case in its own fresh interpreter, first call
FRESH = "c = json.loads(sys.stdin.read()); print(json.dumps(run(c, {})))"
baseline = [child(FRESH, c) for c in cases]

# sequences in one process: list of case indices, results are in the same order
SEQ = ("cs = json.loads(sys.stdin.read()); models = {}\n"
       "print(json.dumps([run(c, models) for c in cs]))")
def sequence(order, fresh_models=False):
    seq = [cases[i] for i in order]
    return child(SEQ if not fresh_models else SEQ.replace("run(c, models)", "run(c, {})"), seq)

rng = random.Random(1)
n = len(cases)
plans = {
    "repeat each case twice in a row": [i for i in range(n) for _ in (0, 1)],
    "forward, shared model objects": list(range(n)),
    "forward, a new model object per call": list(range(n)),
    "reverse": list(range(n))[::-1],
    "shuffled (seed 1)": rng.sample(range(n), n),
    "shuffled (seed 2)": rng.sample(range(n), n),
}
def compare(name, order, results):
    worst = {}
    for i, res in zip(order, results):
        b = np.array([np.nan if v is None else v for v in baseline[i]], float)
        r = np.array([np.nan if v is None else v for v in res], float)
        same_nan = np.array_equal(np.isnan(b), np.isnan(r))
        ok = ~np.isnan(b) & ~np.isnan(r)
        rel = float(np.max(np.abs(r[ok] - b[ok]) / np.maximum(np.abs(b[ok]), 1e-300))) if ok.any() else 0.0
        if not same_nan: rel = float("inf")
        worst[i] = max(worst.get(i, 0.0), rel)
    bad = {i: w for i, w in worst.items() if w > opts.rtol}
    print(f"{name:42s} cases that differ from the fresh-process value: {len(bad):3d}/{n}   worst relative difference {max(worst.values()):.2e}")
    return bad

report = {}
for name, order in plans.items():
    res = sequence(order, fresh_models=name.startswith("forward, a new model"))
    report[name] = compare(name, order, res)

# part 2: the command-line engine (run_cli, the code path of the old website) on the 107 reference cases
here = os.path.dirname(os.path.abspath(__file__))
manifest = [l.rstrip("\n").split("\t", 3) for l in open(os.path.join(here, "..", "reference", "manifest.tsv"))]
cli_args = [m[3] for m in manifest]
CLI_FRESH = ("import strangecalc.model as m; print(json.dumps(m.run_cli(json.loads(sys.stdin.read()))))")
CLI_SEQ = ("import strangecalc.model as m; a = json.loads(sys.stdin.read()); print(json.dumps([m.run_cli(x) for x in a]))")
clean = lambda t: [l for l in t.splitlines() if not l.startswith("INFO in")]
cli_base = [clean(child(CLI_FRESH, a)) for a in cli_args]
cli_bad = {}
for name, order in {"cli: forward": list(range(len(cli_args))), "cli: reverse": list(range(len(cli_args)))[::-1],
                    "cli: shuffled (seed 3)": random.Random(3).sample(range(len(cli_args)), len(cli_args))}.items():
    outs = child(CLI_SEQ, [cli_args[i] for i in order])
    bad = [manifest[i][0] for i, o in zip(order, outs) if clean(o) != cli_base[i]]
    print(f"{name:42s} cases whose printed table differs from the fresh-process one: {len(bad):3d}/{len(cli_args)}")
    if bad: cli_bad[name] = bad[:10]
if cli_bad: print("  e.g.", cli_bad)

allbad = sorted(set().union(*[set(b) for b in report.values()]))
if allbad:
    print("\nPython API cases that changed in some sequence:")
    for i in allbad[:40]:
        c = cases[i]; print(f"  {c['model']} iso{c['iso']} {'electro' if c['electro'] else 'photo'} {c['observable']}")
print("\nresult:", "ORDER DEPENDENCE FOUND" if (allbad or cli_bad) else "no order dependence (Python API and command-line engine)")
sys.exit(1 if (allbad or cli_bad) else 0)
