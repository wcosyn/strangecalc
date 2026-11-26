import matplotlib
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
