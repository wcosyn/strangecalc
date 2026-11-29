#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Expected results for web/tests/requests.json: what the compute API (Python) returns. The web page's JavaScript
(web/compute.js with the WebAssembly module) must reproduce them; see compute-node.mjs.

usage: make-expected.py > expected.json      (needs strangecalc and the api package: pip install . ./api)
"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "api"))
from strangecalc_api import compute
from strangecalc_api.schema import CalcRequest

here = os.path.dirname(os.path.abspath(__file__))
reqs = json.load(open(os.path.join(here, "requests.json")))
out = [compute.run(json.dumps(r)) for r in reqs]
# the API validates the invalid requests too; they must all be rejected
for r in json.load(open(os.path.join(here, "invalid-requests.json"))):
    try:
        compute.run(json.dumps(r))
    except Exception:
        continue
    sys.exit(f"the API accepted an invalid request: {r}")
json.dump(out, sys.stdout)
print(f"{len(out)} requests", file=sys.stderr)
