# SPDX-License-Identifier: GPL-2.0-or-later
import pytest
from fastapi.testclient import TestClient

from strangecalc_api import app as appmod

client = TestClient(appmod.app)

BASE = {"model": "rpr-2011", "iso": 1, "observables": ["totcs"],
        "energy": {"name": "wlab", "value": {"min": 1.0, "max": 2.0, "steps": 5}}}


def post(**over):
    return client.post("/calculate", json={**BASE, **over})


@pytest.fixture(autouse=True)
def _reset_rate():
    appmod._hits.clear()


def test_models():
    r = client.get("/models").json()
    assert "rpr-2011" in r["models"] and "totcs" in r["observables"]["photo"]


def test_total_cross_section_matches_python_api():
    import strangecalc as sc
    r = post().json()
    assert r["columns"] == ["wlab", "qsquared", "totcs"] and len(r["rows"]) == 5
    expect = sc.Model("rpr-2011", 1).observable("totcs", wlab=1.5)
    got = [row for row in r["rows"] if abs(row[0] - 1.5) < 1e-12][0][-1]
    assert got == pytest.approx(float(expect), rel=1e-12)


def test_grid_and_unphysical_points_are_null():
    r = post(observables=["diffcs"], angle={"name": "costhkcm", "value": {"min": -1, "max": 1, "steps": 3}},
             energy={"name": "wlab", "value": {"min": 0.5, "max": 1.5, "steps": 2}}).json()
    assert len(r["rows"]) == 6
    assert r["rows"][0][-1] is None          # below threshold
    assert r["rows"][-1][-1] is not None


def test_csv():
    r = post(**{}) if False else client.post("/calculate?format=csv", json=BASE)
    assert r.headers["content-type"].startswith("text/csv")
    lines = r.text.strip().splitlines()
    assert lines[0] == "wlab,qsquared,totcs" and len(lines) == 6


@pytest.mark.parametrize("over", [
    {"model": "../../etc/passwd"}, {"model": "nope"}, {"iso": 99}, {"iso": 5},
    {"observables": ["totcs; rm -rf /"]}, {"observables": ["diffcs"]},      # diffcs needs an angle
    {"energy": {"name": "wlab; ls", "value": 1.0}},
    {"energy": {"name": "wlab", "value": {"min": 1, "max": 2, "steps": 10**6}}},
    {"energy": {"name": "wlab", "value": {"min": 2, "max": 1, "steps": 3}}},
    {"observables": []}, {"unknown_field": 1},
    {"angle": {"name": "costhkcm", "value": {"min": -1, "max": 1, "steps": 100}},
     "energy": {"name": "wlab", "value": {"min": 1, "max": 2, "steps": 100}}, "observables": ["diffcs"]},
])
def test_rejects_bad_input(over):
    r = post(**over)
    assert r.status_code == 422, r.text


@pytest.mark.parametrize("bad", ["Infinity", "NaN"])
def test_rejects_non_finite(bad):
    body = '{"model":"rpr-2011","iso":1,"observables":["totcs"],"energy":{"name":"wlab","value":%s}}' % bad
    r = client.post("/calculate", content=body, headers={"content-type": "application/json"})
    assert r.status_code == 422


def test_rate_limit(monkeypatch):
    monkeypatch.setattr(appmod, "RATE", 3)
    codes = [client.get("/models").status_code] + [post().status_code for _ in range(4)]
    assert codes[-1] == 429


def test_timeout(monkeypatch):
    monkeypatch.setattr(appmod, "TIMEOUT", 0.0001)
    assert post().status_code == 504
    monkeypatch.setattr(appmod, "TIMEOUT", 30)
    assert post().status_code == 200          # pool recovered


def test_web_catalogue_matches_api():
    """web/models.json (used by the page in WebAssembly mode) must equal GET /models; regenerate with wasm/make-catalogue.py."""
    import json, pathlib
    committed = json.loads((pathlib.Path(__file__).parents[2] / "web" / "models.json").read_text())
    live = client.get("/models").json()
    assert committed["models"] == live["models"]
    assert committed["observables"] == live["observables"]
    assert committed["limits"]["max_points"] == live["limits"]["max_points"]


@pytest.mark.parametrize("observable", ["totcs", "diffcs"])
def test_electroproduction_rejects_observables_the_library_does_not_implement(observable):
    r = post(reaction="electro", observables=[observable], energy={"name": "w", "value": 1.8},
             angle={"name": "costhkcm", "value": 0.3}, qsquared=0.5)
    assert r.status_code == 422 and "electro observable" in r.text
