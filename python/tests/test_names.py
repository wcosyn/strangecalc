# SPDX-License-Identifier: GPL-2.0-or-later
"""Names for the numeric codes (Channel, ElectroNorm, datasets by words): they mean exactly what the numbers mean."""
import numpy as np
import pytest

import strangecalc as sc
from strangecalc import Channel, ElectroNorm


# --- Channel --------------------------------------------------------------------------------------

def test_channel_numbers_are_the_library_numbers():
    assert [int(c) for c in Channel] == list(range(1, 13))
    assert Channel.GP_TO_KPLUS_LAMBDA == 1 and Channel(8) is Channel.GP_TO_PIPLUS_N and Channel.GN_TO_PIMINUS_P == 10
    assert Channel.GN_TO_K0_LAMBDA == 4 and Channel.GN_TO_K0_SIGMA0 == 5 and Channel.GN_TO_KPLUS_SIGMAMINUS == 6
    assert f"{Channel.GP_TO_KPLUS_SIGMA0}" == "2"          # formatting a channel where a number was formatted stays a number


@pytest.mark.parametrize("channel, label, ascii_label, reaction, target", [
    (Channel.GP_TO_KPLUS_LAMBDA, "p(γ,K⁺)Λ", "p(g,K+)Lambda", "γ p → K⁺ Λ", "p"),
    (Channel.GP_TO_K0_SIGMAPLUS, "p(γ,K⁰)Σ⁺", "p(g,K0)Sigma+", "γ p → K⁰ Σ⁺", "p"),
    (Channel.GN_TO_KPLUS_SIGMAMINUS, "n(γ,K⁺)Σ⁻", "n(g,K+)Sigma-", "γ n → K⁺ Σ⁻", "n"),
    (Channel.GN_TO_PIMINUS_P, "n(γ,π⁻)p", "n(g,pi-)p", "γ n → π⁻ p", "n"),
    (Channel.KMINUS_P_TO_G_LAMBDA, "p(K⁻,γ)Λ", "p(K-,g)Lambda", "K⁻ p → γ Λ", "p"),
])
def test_channel_descriptions(channel, label, ascii_label, reaction, target):
    assert (channel.label, channel.ascii_label, channel.reaction, channel.target) == (label, ascii_label, reaction, target)


@pytest.mark.parametrize("value, expected", [
    (1, Channel.GP_TO_KPLUS_LAMBDA), (np.int64(8), Channel.GP_TO_PIPLUS_N), ("10", Channel.GN_TO_PIMINUS_P),
    (Channel.GN_TO_K0_LAMBDA, Channel.GN_TO_K0_LAMBDA),
    ("GP_TO_KPLUS_LAMBDA", Channel.GP_TO_KPLUS_LAMBDA), ("gp to kplus sigma0", Channel.GP_TO_KPLUS_SIGMA0),
    ("K+Lambda", Channel.GP_TO_KPLUS_LAMBDA), ("k+ sigma0", Channel.GP_TO_KPLUS_SIGMA0), ("K0Sigma+", Channel.GP_TO_K0_SIGMAPLUS),
    ("K0 Lambda", Channel.GN_TO_K0_LAMBDA), ("K+Sigma-", Channel.GN_TO_KPLUS_SIGMAMINUS),
    ("pi+ n", Channel.GP_TO_PIPLUS_N), ("pi- p", Channel.GN_TO_PIMINUS_P), ("pi0p", Channel.GP_TO_PI0_P), ("π⁰ n", Channel.GN_TO_PI0_N),
    ("p(g,K+)Lambda", Channel.GP_TO_KPLUS_LAMBDA), ("p(γ,K⁺)Λ", Channel.GP_TO_KPLUS_LAMBDA), ("n(γ,π⁻)p", Channel.GN_TO_PIMINUS_P),
    ("γ p → K⁺ Λ", Channel.GP_TO_KPLUS_LAMBDA), ("gamma p -> K+ Lambda".replace("gamma", "g"), Channel.GP_TO_KPLUS_LAMBDA),
])
def test_channel_parse(value, expected):
    assert Channel.parse(value) is expected


def test_every_name_of_every_channel_parses_back():
    for c in Channel:
        for text in (c.name, c.name.lower(), c.label, c.ascii_label, c.reaction):
            assert Channel.parse(text) is c, text


@pytest.mark.parametrize("bad", ["nonsense", "", "K+", 13, 0, -1])
def test_channel_parse_errors_list_the_choices(bad):
    with pytest.raises(ValueError, match="GP_TO_KPLUS_LAMBDA"):
        Channel.parse(bad)


@pytest.mark.parametrize("bad", [1.5, None, [1], 2.0])
def test_channel_parse_rejects_other_types(bad):
    with pytest.raises(TypeError):
        Channel.parse(bad)


# --- Model ----------------------------------------------------------------------------------------

def test_model_channel_forms_are_the_same_model():
    reference = float(sc.Model("rpr-2011", iso=1).observable("totcs", wlab=1.5))
    for m in (sc.Model("rpr-2011", 1), sc.Model("rpr-2011", Channel.GP_TO_KPLUS_LAMBDA),
              sc.Model("rpr-2011", iso="K+Lambda"), sc.Model("rpr-2011", channel=Channel.GP_TO_KPLUS_LAMBDA),
              sc.Model("rpr-2011", channel="p(g,K+)Lambda"), sc.Model("rpr-2011", channel=1)):
        assert m.iso == 1 and type(m.iso) is int and m.channel is Channel.GP_TO_KPLUS_LAMBDA
        assert float(m.observable("totcs", wlab=1.5)) == reference


def test_model_repr_names_the_channel():
    assert "channel=Channel.GP_TO_KPLUS_LAMBDA" in repr(sc.Model("rpr-2011", 1))


def test_model_needs_exactly_one_of_iso_and_channel():
    with pytest.raises(TypeError, match="needs a channel"):
        sc.Model("rpr-2011")
    with pytest.raises(TypeError, match="not both"):
        sc.Model("rpr-2011", 1, channel=1)


def test_model_unsupported_channel_message_names_the_supported_ones():
    for bad in (4, Channel.GN_TO_K0_LAMBDA, "K0Lambda", 99):
        with pytest.raises(ValueError, match=r"iso must be one of \[1, 2, 3, 8, 10\]") as e:
            sc.Model("rpr-2011", bad)
        assert "p(γ,K⁺)Λ" in str(e.value)
    with pytest.raises(ValueError, match="unknown channel"):
        sc.Model("rpr-2011", "nonsense")


def test_available_channels_agree_with_available_models():
    by_name = sc.available_channels()
    assert {m: [int(c) for c in cs] for m, cs in by_name.items()} == sc.available_models()
    assert all(type(i) is int for isos in sc.available_models().values() for i in isos)           # the old function is unchanged
    assert sc.available_channels("VR-2014") == [Channel.GP_TO_KPLUS_LAMBDA, Channel.GP_TO_PIPLUS_N, Channel.GN_TO_PIMINUS_P]
    with pytest.raises(ValueError, match="unknown model"):
        sc.available_channels("nope")


# --- ElectroNorm ----------------------------------------------------------------------------------

def _electro(norm):
    return sc.Model("rpr-2011", 1, reaction="electro", elec_norm=norm)


def test_electro_norm_names_are_the_numbers():
    kin = dict(w=1.8, costhkcm=np.array([-0.5, 0.2, 0.6]), qsquared=0.5)
    ref = {n: _electro(n).observable("diff_tl_unpol", **kin) for n in (0, 1)}
    assert np.all(np.isfinite(ref[1])) and np.all(ref[1] != 0)
    for name, number in ((ElectroNorm.NO_SQRT2, 0), (ElectroNorm.WITH_SQRT2, 1), ("no_sqrt2", 0), ("With SQRT2", 1), ("1", 1)):
        assert np.array_equal(_electro(name).observable("diff_tl_unpol", **kin), ref[number])
    # what the names say: the LT interference cross section is sqrt(2) larger without the sqrt(2) in the prefactor, nothing else changes
    np.testing.assert_allclose(ref[0] / ref[1], np.sqrt(2.0), rtol=1e-9)
    for obs in ("diff_l", "diff_t", "diff_tt_unpol"):
        np.testing.assert_array_equal(_electro(0).observable(obs, **kin), _electro(1).observable(obs, **kin))


def test_electro_norm_attribute_stays_a_number_and_bad_values_are_refused():
    assert _electro(ElectroNorm.WITH_SQRT2).elec_norm == 1 and type(_electro(ElectroNorm.WITH_SQRT2).elec_norm) is int
    for bad in (2, -1, "usual", None):
        with pytest.raises(ValueError, match="ElectroNorm"):
            _electro(bad)


# --- datasets by name -----------------------------------------------------------------------------

def test_catalogue_accepts_channel_names():
    ref = sc.data.catalogue(1)
    for ch in (Channel.GP_TO_KPLUS_LAMBDA, "K+Lambda", "p(g,K+)Lambda", np.int64(1)):
        assert sc.data.catalogue(ch) == ref
    assert [d.id for d in sc.data.catalogue(Channel.GN_TO_PIMINUS_P)] == [d.id for d in sc.data.catalogue(10)]
    with pytest.raises(ValueError, match="no datasets"):
        sc.data.catalogue(Channel.GP_TO_PI0_P)               # a valid channel, but without data
    with pytest.raises(ValueError, match="no datasets"):
        sc.data.catalogue(7)


def test_catalogue_match_selects_by_words_of_the_description():
    found = sc.data.catalogue("K+Lambda", match="SAPHIR '98")
    assert [d.id for d in found] == [101, 102, 103]
    assert [d.id for d in sc.data.catalogue(1, match="saphir 98 tot")] == [102]
    assert sc.data.catalogue(1, match="no such experiment") == []
    assert sc.data.catalogue(1, match="") == sc.data.catalogue(1)


def test_load_by_channel_name_and_by_words_is_the_same_dataset():
    ref = sc.data.load(1, 102)
    for ds in (sc.data.load(Channel.GP_TO_KPLUS_LAMBDA, 102), sc.data.load("K+Lambda", "saphir 98 tot"),
               sc.data.load(1, "102"), sc.data.catalogue(1, match="saphir 98 tot")[0].load()):
        assert ds.id == 102 and ds.iso == 1 and ds.file == ref.file
        np.testing.assert_array_equal(ds.amplitude, ref.amplitude)
    assert ref.channel is Channel.GP_TO_KPLUS_LAMBDA
    assert sc.data.catalogue(1)[0].channel is Channel.GP_TO_KPLUS_LAMBDA


def test_load_by_words_refuses_ambiguous_and_unknown_descriptions():
    with pytest.raises(ValueError, match=r"matches 3 datasets.*\n.*101: saphir"):
        sc.data.load(1, "saphir 98")
    with pytest.raises(ValueError, match="matches 0 datasets"):
        sc.data.load(1, "no such experiment")
    with pytest.raises(ValueError, match="unknown dataset"):
        sc.data.load(1, 999999)
