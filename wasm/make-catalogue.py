#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Write web/models.json: the model catalogue of the page in WebAssembly mode, identical to what the API's GET /models returns
(models and isospin channels with a parameter set, the observables of each reaction, the limits). Needs the strangecalc package.

usage: make-catalogue.py [--check]      (--check fails if web/models.json is out of date)
"""
import json, os, sys
import strangecalc as sc
from strangecalc.model import OBSERVABLES

HERE = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(HERE, "..", "web", "models.json")
cat = {"models": sc.model.available_models(), "observables": {k: list(v) for k, v in OBSERVABLES.items()},
       "limits": {"max_points": 5000, "max_observables": 12}}
text = json.dumps(cat, indent=1, sort_keys=True) + "\n"
if "--check" in sys.argv:
    if open(path).read() != text:
        sys.exit("web/models.json is out of date; run wasm/make-catalogue.py")
    print("web/models.json is up to date")
else:
    open(path, "w").write(text)
    print("wrote", os.path.normpath(path))
