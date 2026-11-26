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
_UNITS = {"totcs": r"$\sigma$ ($\mu$b)", "diffcs": None}


def _axes(ax):
    if ax is None:
        import matplotlib.pyplot as plt
        _, ax = plt.subplots()
    return ax


def _ylabel(observable, ang_diff):
    if observable == "totcs":
        return r"$\sigma$ ($\mu$b)"
    if observable == "diffcs":
        return (r"$d\sigma/d\Omega$ ($\mu$b/sr)" if ang_diff == "Omega" else r"$d\sigma/dt$ ($\mu$b/GeV$^2$)")
    return observable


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


def data(dataset, xvar, *, observable=None, ax=None, label=None, mask=None, **style):
    """Plot the points of a dataset (with error bars) against ``xvar`` (a kinematic column of the dataset)."""
    ax = _axes(ax)
    ds = dataset.select(observable, mask)
    ok = ds.physical
    style = {"fmt": "o", "ms": 3, "capsize": 1.5, **style}
    ax.errorbar(ds.kin[xvar][ok], ds.amplitude[ok], yerr=ds.error[ok], label=label or dataset.description,
                **style)
    ax.set_xlabel(_XLABELS.get(xvar, xvar))
    return ax
