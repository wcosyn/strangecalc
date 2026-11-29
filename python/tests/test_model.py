# SPDX-License-Identifier: GPL-2.0-or-later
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


def _electro(norm=0):
    return sc.Model("rpr-2011", 1, reaction="electro", elec_norm=norm)


def test_electro_unseparated_cross_section_is_sigma_T_plus_epsilon_sigma_L():
    """diff_t+l (dsigma_U) is the phi-averaged unpolarized cross section sigma_T + eps*sigma_L, not the plain sum T + L."""
    m = _electro()
    pt = dict(w=1.8, costhkcm=0.3, qsquared=0.5)
    T, L = m.observable("diff_t", **pt), m.observable("diff_l", **pt)
    for eps in (0.0, 0.3, 0.6, 1.0):
        assert m.observable("diff_t+l", epsilon=eps, **pt) == pytest.approx(T + eps * L, rel=1e-12)
    assert m.observable("diff_t+l", epsilon=0.6, **pt) != pytest.approx(T + L, rel=1e-3)     # only equal at eps = 1


def test_electro_convention_1_prints_the_interference_cross_sections_sqrt2_smaller():
    """Convention 0 puts sqrt(eps(1+eps)) in front of sigma_LT, convention 1 the usual sqrt(2 eps(1+eps)): the printed sigma_LT is smaller by
    sqrt(2) in convention 1. sigma_L, sigma_T and sigma_TT do not depend on the convention."""
    c0, c1 = _electro(0), _electro(1)
    pt = dict(w=1.8, costhkcm=0.3, qsquared=0.5)
    for obs in ("diff_tl_unpol", "diff_tl_epol"):
        kw = dict(epsilon=0.6) if obs.endswith("epol") else {}
        assert c0.observable(obs, **pt, **kw) / c1.observable(obs, **pt, **kw) == pytest.approx(2 ** 0.5, rel=1e-9)
    for obs in ("diff_l", "diff_t", "diff_tt_unpol"):
        assert c0.observable(obs, **pt) == c1.observable(obs, **pt)


def test_electro_transverse_cross_section_tends_to_the_photoproduction_cross_section():
    """No flux or kinematic factor is attached to the components: sigma_T(Q2 -> 0) is the real-photon cross section."""
    e = _electro().observable("diff_t", w=1.8, costhkcm=0.3, qsquared=1e-5)
    p = sc.Model("rpr-2011", 1).observable("diffcs", w=1.8, costhkcm=0.3)
    assert e == pytest.approx(p, rel=1e-4)


# ---- what depends on epsilon in electroproduction (documented on the web page; the structure below is what the library computes) ----
_EPS_FREE = ["diff_l", "diff_t", "diff_tl_unpol", "diff_tt_unpol", "diff_tl_epol", "diff_tt_epol"]
_EPS_DEPENDENT = ["diff_t+l", "induced_pol_y", "induced_pol_n", "transf_pol_x", "transf_pol_z", "transf_pol_l", "transf_pol_t"]


def test_the_catalogue_lists_exactly_these_electroproduction_observables():
    assert sorted(_EPS_FREE + _EPS_DEPENDENT) == sorted(sc.model.OBSERVABLES["electro"])


@pytest.mark.parametrize("observable", _EPS_FREE)
def test_the_cross_sections_do_not_contain_epsilon(observable):
    """sigma_L, sigma_T, sigma_LT, sigma_TT, sigma_LT' and sigma_TT' are response-function cross sections: no epsilon factor."""
    m = _electro()
    pt = dict(w=1.8, costhkcm=0.3, qsquared=0.5)
    base = m.observable(observable, **pt)
    for eps in (0.1, 0.6, 0.95):
        assert m.observable(observable, epsilon=eps, **pt) == base
    assert m.observable(observable, beam_energy=5.5, **pt) == base


@pytest.mark.parametrize("model,iso", [("rpr-2011", 1), ("VR-2014", 8)])
def test_the_recoil_polarizations_have_the_documented_epsilon_structure(model, iso):
    """P * sigma_U divided by its weight must not depend on epsilon (the weights are shown on the page), and P_n * sigma_U is linear in eps."""
    import numpy as np
    m = sc.Model(model, iso, reaction="electro")
    pt = dict(w=1.8, costhkcm=0.3, qsquared=0.5)
    eps = np.array([0.15, 0.4, 0.7, 0.95])
    U = np.array([m.observable("diff_t+l", epsilon=e, **pt) for e in eps])
    P = lambda o: np.array([m.observable(o, epsilon=e, **pt) for e in eps])
    weights = {"transf_pol_l": np.sqrt(1 - eps ** 2), "transf_pol_t": np.sqrt(1 - eps ** 2), "transf_pol_z": np.sqrt(1 - eps ** 2),
               "transf_pol_x": np.sqrt(eps * (1 - eps)), "induced_pol_y": np.sqrt(eps * (1 + eps))}
    for obs, w in weights.items():
        v = P(obs) * U / w
        assert np.ptp(v) <= 1e-12 * np.abs(v).max(), (obs, v)
    line = P("induced_pol_n") * U
    fit = np.polyval(np.polyfit(eps, line, 1), eps)
    assert np.abs(fit - line).max() <= 1e-12 * np.abs(line).max()


def test_epsilon_from_the_beam_energy_is_the_standard_formula():
    """epsilon = 1/(1 + 2|q|^2/Q^2 tan^2(theta_e/2)) = (1 - y - Q^2/4E^2)/(1 - y + y^2/2 + Q^2/4E^2), y = nu/E, as given on the page."""
    M, W, Q2 = 0.938272, 1.8, 0.5
    m = _electro()
    pt = dict(w=W, costhkcm=0.3, qsquared=Q2)
    T, L = m.observable("diff_t", **pt), m.observable("diff_l", **pt)
    nu = (W * W - M * M + Q2) / (2 * M)
    for E in (2.0, 3.0, 5.5, 11.0):
        eps_lib = (m.observable("diff_t+l", beam_energy=E, **pt) - T) / L
        y = nu / E
        assert eps_lib == pytest.approx((1 - y - Q2 / (4 * E * E)) / (1 - y + y * y / 2 + Q2 / (4 * E * E)), rel=1e-9)
