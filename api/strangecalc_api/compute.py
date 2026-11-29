# SPDX-License-Identifier: GPL-2.0-or-later
"""The calculation itself. Runs inside a worker process (see app.py), because the C++ library keeps global
state and calls exit() on some errors."""
from __future__ import annotations

import itertools
from typing import Dict, List

import numpy as np

import strangecalc as sc
from strangecalc.model import OBSERVABLES

from .schema import CalcRequest, Scan

ENERGY_VARS = ("w", "wlab", "wcm", "s")
ANGLE_VARS = ("costhkcm", "t", "u")


def validate(req: CalcRequest) -> None:
    """Whitelist checks that need the model catalogue. Raises ValueError with a client-readable message."""
    models = sc.model.available_models()
    if req.model not in models:
        raise ValueError(f"unknown model {req.model!r}; available: {sorted(models)}")
    if req.iso not in models[req.model]:
        raise ValueError(f"model {req.model!r} has no iso={req.iso}; available: {models[req.model]}")
    bad = [o for o in req.observables if o not in OBSERVABLES[req.reaction]]
    if bad:
        raise ValueError(f"unknown {req.reaction} observable(s) {bad}")
    if req.energy.name not in ENERGY_VARS:
        raise ValueError(f"energy variable must be one of {ENERGY_VARS}")
    if req.angle is not None and req.angle.name not in ANGLE_VARS:
        raise ValueError(f"angle variable must be one of {ANGLE_VARS}")
    if req.angle is None and any(o != "totcs" for o in req.observables):
        raise ValueError("an angle variable is required for every observable except totcs")
    if req.reaction == "electro" and req.epsilon is not None and req.beam_energy is not None:
        raise ValueError("give epsilon or beam_energy, not both")


def _axis(v) -> np.ndarray:
    return np.linspace(v.min, v.max, v.steps) if isinstance(v, Scan) else np.array([float(v)])


def run(req_json: str) -> Dict[str, object]:
    """Compute the grid. Returns {"columns": [...], "rows": [[...], ...]} with NaN as None."""
    req = CalcRequest.model_validate_json(req_json)
    validate(req)
    axes = [("energy", req.energy.name, _axis(req.energy.value))]
    if req.angle is not None:
        axes.append(("angle", req.angle.name, _axis(req.angle.value)))
    axes.append(("q", "qsquared", _axis(req.qsquared)))
    grids = np.meshgrid(*[a[2] for a in axes], indexing="ij")
    flat = {name: g.ravel() for (_, name, _), g in zip(axes, grids)}
    model = sc.Model(req.model, req.iso, pure_background=req.pure_background, reaction=req.reaction,
                     ang_diff=req.ang_diff, elec_norm=req.elec_norm)
    extra = {}
    if req.reaction == "electro":
        if req.epsilon is not None:
            extra["epsilon"] = req.epsilon
        if req.beam_energy is not None:
            extra["beam_energy"] = req.beam_energy
    kin = {k: v for k, v in flat.items() if k != "qsquared"}
    columns: List[str] = list(flat) + list(req.observables)
    data = [flat[k] for k in flat]
    for obs in req.observables:
        data.append(model.observable(obs, qsquared=flat["qsquared"], **kin, **extra))
    arr = np.column_stack(data)
    rows = [[None if not np.isfinite(x) else float(x) for x in r] for r in arr]
    return {"columns": columns, "rows": rows}
