# SPDX-License-Identifier: GPL-2.0-or-later
"""matplotlib helpers: model curves and experimental data on the same axes.

>>> import numpy as np, strangecalc as sc
>>> from strangecalc import plot
>>> m = sc.Model("rpr-2011", 1)
>>> ax = plot.curve(m, "totcs", "wlab", np.linspace(0.92, 2.6, 100), label="RPR-2011")
>>> plot.data(sc.data.load(1, 102), "wlab", ax=ax, label="SAPHIR 1998")
"""
from __future__ import annotations

import numpy as np

_XLABELS = {"wlab": r"$E_\gamma^{\rm lab}$ (GeV)", "wcm": r"$E_\gamma^{\rm cm}$ (GeV)", "w": r"$W$ (GeV)",
            "costhkcm": r"$\cos\theta_{K}^{\rm cm}$", "t": r"$t$ (GeV$^2$)", "qsquared": r"$Q^2$ (GeV$^2$)"}
_POL = {"S": r"$\Sigma$", "T": r"$T$", "P": r"$P$", "E": r"$E$", "F": r"$F$", "G": r"$G$", "H": r"$H$"}
_LABELS = {
    "totcs": r"$\sigma$ ($\mu$b)",
    **_POL,
    "C_x": r"$C_{x}$", "C_z": r"$C_{z}$", "O_x": r"$O_{x}$", "O_z": r"$O_{z}$",
    "C_xp": r"$C_{x'}$", "C_zp": r"$C_{z'}$", "O_xp": r"$O_{x'}$", "O_zp": r"$O_{z'}$",
    "T_x": r"$T_{x}$", "T_z": r"$T_{z}$", "L_x": r"$L_{x}$", "L_z": r"$L_{z}$",
    "T_xp": r"$T_{x'}$", "T_zp": r"$T_{z'}$", "L_xp": r"$L_{x'}$", "L_zp": r"$L_{z'}$",
    "diff_l": r"$d\sigma_L/d\Omega$", "diff_t": r"$d\sigma_T/d\Omega$", "diff_t+l": r"$d\sigma_{T+L}/d\Omega$",
    "diff_tl_unpol": r"$d\sigma_{LT}/d\Omega$", "diff_tt_unpol": r"$d\sigma_{TT}/d\Omega$",
    "diff_tl_epol": r"$d\sigma_{LT'}/d\Omega$", "diff_tt_epol": r"$d\sigma_{TT'}/d\Omega$",
    "induced_pol_y": r"$P_y$", "induced_pol_n": r"$P_n$",
    "transf_pol_x": r"$P_{x'}$", "transf_pol_z": r"$P_{z'}$", "transf_pol_l": r"$P_{l}$", "transf_pol_t": r"$P_{t}$",
}


def _axes(ax):
    if ax is None:
        import matplotlib.pyplot as plt
        _, ax = plt.subplots()
    return ax


def _ylabel(observable, ang_diff):
    """LaTeX axis label of an observable (the amplitudes ``a1_R`` etc. keep their code name)."""
    if observable == "diffcs":
        return (r"$d\sigma/d\Omega$ ($\mu$b/sr)" if ang_diff == "Omega" else r"$d\sigma/dt$ ($\mu$b/GeV$^2$)")
    if observable.startswith("diff_") and ang_diff == "t":
        return _LABELS[observable].replace(r"d\Omega", "dt")
    return _LABELS.get(observable, observable)


def citation(dataset) -> str:
    """Short source string of a dataset for a legend: its journal reference, else its arXiv id; ``""`` if the source is not known."""
    ref = getattr(dataset, "reference", None) or {}
    if ref.get("journal"):
        return f"{ref['journal']} ({ref['year']})" if ref.get("year") else str(ref["journal"])
    if ref.get("arxiv"):
        return f"arXiv:{ref['arxiv']}"
    if ref.get("status") in ("thesis", "unpublished"):
        return "unpublished"
    return ""


def curve(model, observable, xvar, x, *, ax=None, label=None, **fixed):
    """Plot ``model`` for one observable against ``xvar`` (``x`` is the array of values).

    Every other kinematic variable is fixed with a keyword, e.g. ``wlab=1.5`` for an angular
    distribution or ``costhkcm=0.0`` for an excitation function. Points outside the physical
    region are not drawn.
    """
    ax = _axes(ax)
    x = np.asarray(x, dtype=float)
    y = model.observable(observable, **{xvar: x}, **fixed)
    line, = ax.plot(x, y, label=label)
    ax.set_xlabel(_XLABELS.get(xvar, xvar))
    ax.set_ylabel(_ylabel(observable, fixed.get("ang_diff", model.ang_diff)))
    return ax


def data(dataset, xvar, *, observable=None, ax=None, label=None, mask=None, cite=False, **style):
    """Plot the points of a dataset (with error bars) against ``xvar`` (a kinematic column of the dataset).

    ``cite=True`` appends the paper reference found in the data file (see :func:`citation`) to the legend label.
    """
    ax = _axes(ax)
    label = label or dataset.description
    if cite and citation(dataset):
        label = f"{label} [{citation(dataset)}]"
    ds = dataset.select(observable, mask)
    ok = ds.physical
    style = {"fmt": "o", "ms": 3, "capsize": 1.5, **style}
    ax.errorbar(ds.kin[xvar][ok], ds.amplitude[ok], yerr=ds.error[ok], label=label,
                **style)
    ax.set_xlabel(_XLABELS.get(xvar, xvar))
    return ax
