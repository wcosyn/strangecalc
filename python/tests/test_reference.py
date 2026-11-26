"""Replay every reference case (output of the original 2014 binary) through the Python module."""
import math

import pytest

from conftest import REFERENCE, manifest, numeric_rows, run_cli_fresh

CASES = sorted(manifest())


@pytest.mark.parametrize("case", CASES)
def test_matches_original_binary(case):
    ref_text = (REFERENCE / "data" / f"{case}.txt").read_text()
    new_text = run_cli_fresh(manifest()[case])
    ref, new = numeric_rows(ref_text), numeric_rows(new_text)
    assert len(new) == len(ref)
    for i, (a, b) in enumerate(zip(new, ref)):
        assert len(a) == len(b)
        for j, (x, y) in enumerate(zip(a, b)):
            assert math.isclose(x, y, rel_tol=1e-3, abs_tol=1e-12), f"{case} row {i} col {j}: {x} vs {y}"
