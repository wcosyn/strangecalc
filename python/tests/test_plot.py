# SPDX-License-Identifier: GPL-2.0-or-later
import pytest
matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import numpy as np

import strangecalc as sc
from strangecalc import plot


def test_curve_and_data(tmp_path):
    m = sc.Model("rpr-2011", 1)
    ax = plot.curve(m, "totcs", "wlab", np.linspace(0.95, 2.5, 20), label="RPR-2011")
    plot.data(sc.data.load(1, 102), "wlab", ax=ax)
    ax.figure.savefig(tmp_path / "totcs.png")
    assert (tmp_path / "totcs.png").stat().st_size > 1000


def test_every_observable_has_a_label():
    for obs in sc.model.OBSERVABLES["photo"] + sc.model.OBSERVABLES["electro"]:
        assert plot._ylabel(obs, "Omega")
    assert plot._ylabel("S", "Omega") == r"$\Sigma$"
    assert "dt" in plot._ylabel("diff_l", "t")


def test_citation_in_legend():
    ds = sc.data.load(1, 102)
    ax = plot.data(ds, "wlab", cite=True)
    assert "Phys.Lett.B 445 20 (1998)" in ax.get_legend_handles_labels()[1][0]
