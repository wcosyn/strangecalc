# SPDX-License-Identifier: GPL-2.0-or-later
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / "reference"


def manifest():
    cases = {}
    for line in (REFERENCE / "manifest.tsv").read_text().splitlines():
        cid, _rc, _n, args = line.split("\t", 3)
        cases[cid] = " ".join(args.split())
    return cases


def run_cli_fresh(arguments: str) -> str:
    """Run the original engine in a fresh interpreter (it keeps static state between runs)."""
    code = "import sys, strangecalc.model as m; sys.stdout.write(m.run_cli(sys.argv[1]))"
    out = subprocess.run([sys.executable, "-c", code, arguments], capture_output=True, text=True,
                         check=True, timeout=900)
    # drop library INFO chatter
    return "\n".join(l for l in out.stdout.splitlines() if not l.startswith("INFO in"))


def numeric_rows(text: str):
    rows = text.splitlines()[3:]   # name, unit, rule
    return [[float(x) for x in r.split()] for r in rows if r.strip()]


@pytest.fixture(scope="session")
def cases():
    return manifest()
