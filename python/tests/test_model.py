"""The array API against the original command-line engine and its error handling."""
import numpy as np
import pytest

import strangecalc as sc
from conftest import numeric_rows, run_cli_fresh


def test_available_models():
    models = sc.available_models()
    assert models["rpr-2011"] == [1]
    assert models["VR-2014"] == [1, 8, 10]


def test_totcs_matches_cli():
    rows = numeric_rows(run_cli_fresh(
        "type=photo iso=1 model=rpr-2011 elec-norm=0 obs=totcs ang-diff=Omega energy-var=wlab,0.95,2.6,steps:12"))
    w, cs = np.array(rows).T
    m = sc.Model("rpr-2011", 1)
    np.testing.assert_allclose(m.observable("totcs", wlab=w), cs, rtol=1e-3)


def test_diffcs_grid_matches_cli():
    rows = numeric_rows(run_cli_fresh(
        "type=photo iso=1 model=rpr-2011 elec-norm=0 obs=diffcs ang-diff=Omega "
        "energy-var=wlab,1.1,1.5,2.0,list angular-var=costhkcm,-0.9,0.9,steps:7"))
    w, c, cs = np.array(rows).T
    m = sc.Model("rpr-2011", 1)
    np.testing.assert_allclose(m.observable("diffcs", wlab=w, costhkcm=c), cs, rtol=1e-3)
    # broadcasting: a grid in one call
    grid = m.observable("diffcs", wlab=np.array([1.1, 1.5, 2.0])[:, None], costhkcm=np.linspace(-0.9, 0.9, 8))
    assert grid.shape == (3, 8)
    np.testing.assert_allclose(grid.ravel(), cs, rtol=1e-3)


def test_dsdt_uses_negative_t():
    rows = numeric_rows(run_cli_fresh(
        "type=photo iso=1 model=rpr-2011 elec-norm=0 obs=diffcs ang-diff=t energy-var=wlab,1.5,list "
        "angular-var=t,0.1,0.3,0.5,list"))
    w, mt, cs = np.array(rows).T
    m = sc.Model("rpr-2011", 1, ang_diff="t")
    np.testing.assert_allclose(m.observable("diffcs", wlab=w, t=-mt), cs, rtol=1e-3)


def test_electro_with_epsilon_matches_cli():
    rows = numeric_rows(run_cli_fresh(
        "type=electro iso=1 model=rpr-2011 elec-norm=0 obs=diff_t+l,induced_pol_y ang-diff=Omega "
        "energy-var=w,1.9,list angular-var=costhkcm,-0.5,0.5,list Q2-var=qsquared,0.5,list "
        "electron-var=epsilon,0.5,list"))
    eps, q2, w, c, dtl, py = np.array(rows).T
    m = sc.Model("rpr-2011", 1, reaction="electro")
    np.testing.assert_allclose(m.observable("diff_t+l", w=w, costhkcm=c, qsquared=q2, epsilon=eps), dtl, rtol=1e-3)
    np.testing.assert_allclose(m.observable("induced_pol_y", w=w, costhkcm=c, qsquared=q2, epsilon=eps), py,
                               rtol=1e-3, atol=1e-9)


def test_below_threshold_is_nan():
    m = sc.Model("rpr-2011", 1)
    out = m.observable("totcs", wlab=[0.5, 1.5])
    assert np.isnan(out[0]) and out[1] > 0


def test_other_energy_variables_agree():
    m = sc.Model("rpr-2011", 1)
    a = m.observable("totcs", wlab=1.5)
    # W from the lab photon energy: W^2 = mp^2 + 2 mp E
    mp = 0.938272
    w = np.sqrt(mp**2 + 2 * mp * 1.5)
    np.testing.assert_allclose(m.observable("totcs", w=w), a, rtol=1e-3)


@pytest.mark.parametrize("kwargs, match", [
    (dict(observable="nonsense", wlab=1.5), "unknown photo observable"),
    (dict(observable="diffcs", wlab=1.5), "exactly one energy"),
    (dict(observable="totcs", wlab=1.5, w=1.9), "exactly one energy"),
    (dict(observable="totcs", wlab=1.5, bogus=1), "unexpected"),
])
def test_bad_arguments(kwargs, match):
    with pytest.raises(ValueError, match=match):
        sc.Model("rpr-2011", 1).observable(**kwargs)


def test_bad_model():
    with pytest.raises(ValueError, match="no parameter set"):
        sc.Model("rpr-2011", 2)
    with pytest.raises(ValueError):
        sc.Model("rpr-2011", 7)


def test_overlong_kinematics_format_is_refused_not_overflowed():
    """TKinematics keeps the format string in a 100-byte buffer: a longer one must give a clean error exit, not a heap overflow."""
    import subprocess, sys
    code = ("import numpy as np, strangecalc as sc; from strangecalc import _core;"
            "m = sc.model.Model('rpr-2011', 1)._core; a = np.array([1500.0]);"
            "m.calculate('wlab:costhkcm:qsquared' + ':x' * 60, a, a, a, 'totcs', False, True, 0, a * np.nan, a * np.nan)")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
    assert r.returncode == 1, (r.returncode, r.stderr[-300:])          # exit(1), not a crash (negative) and not success
    assert "format string is too long" in r.stderr


@pytest.mark.parametrize("arguments", [
    "", "foo", "type=photo", "type=photo iso=1", "type=nothing iso=1 model=rpr-2011 obs=totcs energy-var=wlab,1.5",
    "type=photo iso=1 model=rpr-2011 obs=totcs energy-var=wlab",                       # a variable without a value
    "type=photo iso=1 model=rpr-2011 obs=totcs energy-var=wlab,1.0,2.0",               # a range without its steps
    "type=photo iso=1 model=rpr-2011 obs=totcs energy-var=wlab,list",                  # a list without values
    "type=photo iso=1 model=rpr-2011 obs=diffcs ang-diff=Omega energy-var=wlab,1.5",   # an angular observable without an angle
])
def test_malformed_cli_arguments_give_an_error_not_an_abort(arguments):
    """The command-line engine used to index past the end of a vector (abort) on missing or malformed arguments."""
    import subprocess, sys
    r = subprocess.run([sys.executable, "-c", "import sys, strangecalc.model as m; m.run_cli(sys.argv[1])", arguments],
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 1, (r.returncode, r.stderr[-300:])                    # a clean exit(1), not a signal
    assert "ERROR:" in r.stderr, r.stderr[-300:]


@pytest.mark.parametrize("observable", ["totcs", "diffcs"])
def test_electroproduction_has_no_total_or_plain_differential_cross_section(observable):
    """The library exits ("Observable of type 'totcs' not implemented!") for these; Python must refuse them up front."""
    m = sc.Model("rpr-2011", 1, reaction="electro")
    assert observable not in sc.model.OBSERVABLES["electro"]
    with pytest.raises(ValueError, match="unknown electro observable"):
        m.observable(observable, w=1.8, costhkcm=0.3, qsquared=0.5)
