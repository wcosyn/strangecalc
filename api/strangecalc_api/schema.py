# SPDX-License-Identifier: GPL-2.0-or-later
"""Request validation. Everything a client sends is checked against whitelists and numeric ranges here;
nothing user-supplied is ever put into a command line or file name."""
from __future__ import annotations

from typing import Annotated, List, Literal, Optional, Union

from pydantic import BaseModel, ConfigDict, Field, model_validator

MAX_POINTS = 5000          # total grid points per request (all observables share the grid)
MAX_OBSERVABLES = 12


class Scan(BaseModel):
    """A kinematic variable scanned over a range."""
    model_config = ConfigDict(extra="forbid")
    min: float = Field(allow_inf_nan=False)
    max: float = Field(allow_inf_nan=False)
    steps: int = Field(ge=1, le=MAX_POINTS)

    @model_validator(mode="after")
    def _order(self):
        if self.max < self.min:
            raise ValueError("max must not be smaller than min")
        if self.steps == 1 and self.max != self.min:
            raise ValueError("steps=1 needs min == max")
        return self


Finite = Annotated[float, Field(allow_inf_nan=False)]
Value = Union[Finite, Scan]


class Variable(BaseModel):
    model_config = ConfigDict(extra="forbid")
    name: str
    value: Value


class CalcRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    model: str = Field(max_length=40)
    iso: int
    reaction: Literal["photo", "electro"] = "photo"
    pure_background: bool = False
    observables: List[str] = Field(min_length=1, max_length=MAX_OBSERVABLES)
    ang_diff: Literal["Omega", "t"] = "Omega"
    elec_norm: Literal[0, 1] = 0
    energy: Variable
    angle: Optional[Variable] = None
    qsquared: Value = 0.0
    epsilon: Optional[float] = Field(default=None, allow_inf_nan=False)
    beam_energy: Optional[float] = Field(default=None, allow_inf_nan=False, gt=0)

    @model_validator(mode="after")
    def _size(self):
        n = 1
        for v in (self.energy.value, self.angle.value if self.angle else 0.0, self.qsquared):
            if isinstance(v, Scan):
                n *= v.steps
        if n > MAX_POINTS:
            raise ValueError(f"grid has {n} points; the limit is {MAX_POINTS}")
        return self
