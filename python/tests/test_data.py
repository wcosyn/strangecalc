# SPDX-License-Identifier: GPL-2.0-or-later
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


def test_reference_comes_from_the_curated_table():
    ref = sc.data.load(1, 102).reference            # SAPHIR 1998 total cross section
    assert ref["journal"] == "Phys.Lett.B 445 20" and ref["year"] == "1998"
    assert ref["doi"] == "10.1016/S0370-2693(98)01393-8" and ref["basis"] == "file"
    assert ref["sources"] == ["saphir98"]


def test_arxiv_listing_links_to_the_published_paper():
    ref = sc.data.load(1, 127).reference            # GRAAL 2008: the file cites arXiv:0807.3839
    assert ref["arxiv"] == "0807.3839" and ref["journal"] == "Eur.Phys.J.A 39 149"


@pytest.mark.parametrize("iso", sc.data.ISOSPIN_CHANNELS)
def test_every_dataset_has_a_row_in_the_reference_table(iso):
    """A new dataset must be given a source in share/data/references.csv (see tools/fetch-sources.py)."""
    srcs = sc.data.sources()
    for info in sc.data.catalogue(iso):
        ref = sc.data.load(iso, info.id).reference
        assert ref.get("sources"), f"dataset {info.id} of iso={iso} is not in references.csv"
        assert all(k in srcs for k in ref["sources"])


def test_clas_beam_asymmetries_are_the_hassall_thesis():
    """The 'unpublished' CLAS beam asymmetries of the neutron channels (identified 2026-11-30 by digitizing the thesis plots)."""
    for iso in (4, 5):
        ref = sc.data.load(iso, 101).reference
        assert ref["sources"] == ["clas-hassall10"] and ref["status"] == "thesis" and ref["hepdata"] == []
    assert "POSSIBLE ERROR" in sc.data.load(5, 101).reference["note"]


def test_k0_sigma_sources():
    """The K0 Sigma+ sets once listed as unknown (identified 2026-11-30 against the thesis and HEPData)."""
    ref = sc.data.load(3, 109).reference            # CLAS '03: the Ph.D. thesis named in the file
    assert ref["status"] == "thesis" and ref["sources"] == ["clas-carnahan03"] and ref["basis"] == "file"
    ref = sc.data.load(3, 113).reference            # MAMI-C '12: preliminary, published as Aguar-Bartolome et al. 2013
    assert ref["journal"] == "Phys.Rev.C 88 044601" and ref["hepdata_check"] == "equal-partial"


@pytest.mark.parametrize("iso", sc.data.ISOSPIN_CHANNELS)
def test_no_phantom_last_point(iso):
    """The importers size their loop by counting newlines; a trailing blank line used to add the last record a second time
    (diff.leps.06, jlab_e93_018, cxz_clas). The last two points of a dataset must differ."""
    for info in sc.data.catalogue(iso):
        ds = sc.data.load(iso, info.id)
        if len(ds) < 2:
            continue
        same = (ds.observable[-1] == ds.observable[-2] and ds.amplitude[-1] == ds.amplitude[-2]
                and ds.error[-1] == ds.error[-2] and all(v[-1] == v[-2] for v in ds.kin.values()))
        assert not same, f"{iso}/{info.id} {ds.file}: the last point is duplicated"


def test_hepdata_cross_check_is_recorded():
    """references.csv records how each dataset compares with the HEPData record of its paper (tools/check-hepdata.py)."""
    ref = sc.data.load(1, 102).reference            # SAPHIR 1998 total cross section: identical to HEPData
    assert ref["hepdata_check"] == "equal" and ref["hepdata"] == ["https://www.hepdata.net/record/ins483236"]
    assert ref["hepdata_tables"] == "ins483236 Table 1"
    assert sc.data.load(1, 118).reference["hepdata_tables"] == "ins701097 Tables 7, 9-14"       # Sumihama et al., K+ Lambda
    ref = sc.data.load(6, 103).reference            # CLAS 2010 K+ Sigma-: dsigma/dOmega against HEPData's dsigma/dcos
    assert ref["hepdata_check"] == "equal-converted"
    allowed = {None, "equal", "equal-partial", "equal-converted", "approximate", "differs"}
    for iso in sc.data.ISOSPIN_CHANNELS:
        for info in sc.data.catalogue(iso):
            ref = sc.data.load(iso, info.id).reference
            assert ref["hepdata_check"] in allowed
            assert bool(ref["hepdata_check"]) == bool(ref["hepdata"]), (iso, info.id)
