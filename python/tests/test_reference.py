# SPDX-License-Identifier: GPL-2.0-or-later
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


# Cases that used to come out truncated or wrong when run after other cases in the same process: the calculator kept its
# kinematics and calculation settings in function-local statics (photo after electro, different variable lists, ...).
SAME_PROCESS = ["rpr-2007_iso1_photo_dsdt", "VR-2014_iso10_photo_amp", "VR-2014_iso1_photo_pol", "variants_photo_stepsz",
                "variants_photo_w", "rpr-2011_iso1_electro_eps", "rpr-2007_iso2_photo_amp", "rpr-2011_iso1_photo_dsdt"]


def test_run_cli_is_repeatable_in_one_process():
    """Several cases in ONE interpreter, in a mixed order, must each match the reference (not only a fresh interpreter)."""
    import strangecalc.model as m
    cases = [c for c in SAME_PROCESS if c in manifest()]
    assert len(cases) >= 6
    for case in cases + cases[::-1]:
        ref = numeric_rows((REFERENCE / "data" / f"{case}.txt").read_text())
        new = numeric_rows("\n".join(l for l in m.run_cli(manifest()[case]).splitlines() if not l.startswith("INFO in")))
        assert len(new) == len(ref), f"{case}: {len(new)} rows after earlier cases, reference has {len(ref)}"
        for i, (a, b) in enumerate(zip(new, ref)):
            for j, (x, y) in enumerate(zip(a, b)):
                assert math.isclose(x, y, rel_tol=1e-3, abs_tol=1e-12), f"{case} row {i} col {j}: {x} vs {y}"
