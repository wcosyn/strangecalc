#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""List the experimental-data files that initialising each model opens.

Initialising a model loads the datasets it was fitted to (the library builds its chi-squared data structure; the numbers
matter: leaving them out changes some results at the 1e-3 level). The browser build must therefore ship these files.
Writes wasm/data-files.json ({"<model>/iso<N>": [files relative to share/data]}) and wasm/data-files.txt (their union).
Needs strace and a built strangecalc Python package.
"""
import json, os, re, subprocess, sys, tempfile
import strangecalc as sc

HERE = os.path.dirname(os.path.abspath(__file__))
share = str(sc.model._share_dir())
prefix = os.path.join(share, "data") + "/"
result = {}
for name, isos in sc.model.available_models().items():
    for iso in isos:
        with tempfile.NamedTemporaryFile("r") as log:
            code = f"import strangecalc as sc; sc.Model({name!r}, {iso})"
            subprocess.run(["strace", "-f", "-e", "trace=openat", "-o", log.name, sys.executable, "-c", code],
                           check=True, capture_output=True)
            files = set()
            for line in open(log.name):
                m = re.search(r'openat\(.*?"([^"]+)", [^)]*\) = (\d+)', line)
                if m and m.group(1).startswith(prefix):
                    files.add(m.group(1)[len(prefix):])
        result[f"{name}/iso{iso}"] = sorted(files)
json.dump(result, open(os.path.join(HERE, "data-files.json"), "w"), indent=1, sort_keys=True)
union = sorted(set(f for v in result.values() for f in v))
open(os.path.join(HERE, "data-files.txt"), "w").write("\n".join(union) + "\n")
size = sum(os.path.getsize(prefix + f) for f in union)
print(f"{len(result)} model channels, {len(union)} files, {size / 1024:.0f} kB")
for k, v in sorted(result.items()):
    print(f"  {k}: {len(v)}")
