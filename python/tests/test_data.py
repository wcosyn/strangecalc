import numpy as np
import pytest

import strangecalc as sc


def test_catalogue():
    cat = sc.data.catalogue(1)
    assert len(cat) > 50
    assert cat[1].id == 102 and "tot. cross sec." in cat[1].description
    with pytest.raises(ValueError):
        sc.data.catalogue(7)


def test_load_saphir98_total_cross_section():
    ds = sc.data.load(1, 102)
    assert ds.reaction == "photo" and len(ds) == 24
    assert ds.observables == ["totcs"]
    # first bin 0.900-0.925 GeV: 0.0627 +- (0.0351, 0.0247) -> quadrature sum
    assert ds.amplitude[0] == pytest.approx(0.0627)
    assert ds.error[0] == pytest.approx(np.hypot(0.0351, 0.0247), rel=1e-6)
    assert ds.wlab[0] == pytest.approx(0.9125)           # bin centre, in GeV
    assert ds.physical.all()
    # kinematics are consistent: W^2 = mp^2 + 2 mp E
    mp = 0.938272
    np.testing.assert_allclose(ds.w, np.sqrt(mp**2 + 2 * mp * ds.wlab), rtol=1e-3)


def test_unknown_dataset():
    with pytest.raises(ValueError, match="unknown dataset"):
        sc.data.load(1, 999)


def test_select_and_frame():
    ds = sc.data.load(1, 104)
    assert len(ds.select(mask=ds.wlab < 1.2)) < len(ds)
    assert len(ds.select("nothing")) == 0


def test_predict_and_chi2():
    ds = sc.data.load(1, 102)
    m = sc.Model("rpr-2011", 1)
    pred = ds.predict(m)
    assert pred.shape == (len(ds),) and np.isfinite(pred).all()
    # the model describes the total cross section reasonably: chi2/N of order one to a few tens
    assert 0.1 < ds.chi2(m) / len(ds) < 100


@pytest.mark.parametrize("iso", sc.data.ISOSPIN_CHANNELS)
def test_every_catalogued_dataset_loads(iso):
    for info in sc.data.catalogue(iso):
        ds = sc.data.load(iso, info.id)
        assert len(ds) > 0 and np.isfinite(ds.amplitude).all() and np.isfinite(ds.error).all()


def test_reference_scraped_from_header():
    ref = sc.data.load(1, 102).reference            # SAPHIR 1998 total cross section
    assert set(ref) == {"arxiv", "journal"}
    assert "445" in ref["journal"]
