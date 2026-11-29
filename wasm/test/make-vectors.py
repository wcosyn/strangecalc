#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Test vectors for the WebAssembly module: inputs of strangecalc::CoreModel::calculate and the values the native Python
module returns for them (so WebAssembly is pinned to Python, which is pinned to the 2014 binary by the reference tests).

usage: make-vectors.py > vectors.json
"""
import json, sys
import numpy as np
import strangecalc as sc
from strangecalc import _core

NAN = float("nan")
SHARE = sc.model._share_dir()
ISO_DIR = {1: "1+4", 2: "2+6", 3: "3+5", 8: "8+10", 10: "8+10"}

def spec(name, iso):
    sub = "1" if name == "VR-2014" and iso == 1 else ISO_DIR[iso]
    return str(SHARE / "models" / name / f"iso{sub}" / "init" / "fit_specification")

def case(name, iso, observable, electro, fmt, v1, v2, v3, dsdomega=True, norm=0, beam=None, eps=None):
    n = len(v1)
    nanv = [NAN] * n
    model = _core.Model(spec(name, iso), iso)
    arr = lambda x: np.asarray(x, dtype=float)
    expected = model.calculate(fmt, arr(v1), arr(v2), arr(v3), observable, electro, dsdomega, norm,
                               arr(beam or nanv), arr(eps or nanv))
    j = lambda a: [None if x != x else float(x) for x in a]
    return {"model": name, "iso": iso, "observable": observable, "electro": electro, "format": fmt,
            "v1": j(v1), "v2": j(v2), "v3": j(v3), "dsdomega": dsdomega, "elec_norm": norm,
            "beam_energy": j(beam or nanv), "epsilon": j(eps or nanv), "expected": j(expected)}

cases = []
wlab = list(np.linspace(0.9, 2.6, 12) * 1000)           # MeV; the first points are below threshold
cos = list(np.linspace(-0.9, 0.9, 12))
zeros = [0.0] * 12
for name, isos in sc.model.available_models().items():
    for iso in isos:
        for obs in ("totcs", "diffcs", "S", "P", "T", "C_x", "O_z", "a1_R", "h2_I"):
            cases.append(case(name, iso, obs, False, "wlab:costhkcm:qsquared", wlab, cos, zeros))
        cases.append(case(name, iso, "diffcs", False, "wlab:t:qsquared", wlab, [-0.1e6] * 12, zeros, dsdomega=False))
# electroproduction: a few channels, with epsilon and with the beam energy
w = list(np.linspace(1.6, 2.3, 8) * 1000)
cosw = list(np.linspace(-0.8, 0.8, 8))
q2 = [0.5e6] * 8
for name, iso in (("rpr-2011", 1), ("rpr-2007", 1), ("rpr-2007", 2), ("VR-2014", 8), ("VR-2014", 10)):
    for obs in ("diff_l", "diff_t", "diff_tl_unpol"):
        cases.append(case(name, iso, obs, True, "w:costhkcm:qsquared", w, cosw, q2))
    for obs in ("diff_t+l", "diff_tl_epol", "induced_pol_y", "transf_pol_z"):
        cases.append(case(name, iso, obs, True, "w:costhkcm:qsquared", w, cosw, q2, eps=[0.6] * 8))
        cases.append(case(name, iso, obs, True, "w:costhkcm:qsquared", w, cosw, q2, beam=[5500.0] * 8))
    cases.append(case(name, iso, "diff_tl_unpol", True, "w:costhkcm:qsquared", w, cosw, q2, norm=1))
json.dump(cases, sys.stdout)
print(f"{len(cases)} cases", file=sys.stderr)
