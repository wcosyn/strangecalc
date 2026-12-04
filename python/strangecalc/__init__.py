# SPDX-License-Identifier: GPL-2.0-or-later
"""Python interface to the Ghent strangecalc models.

>>> import numpy as np, strangecalc as sc
>>> m = sc.Model("rpr-2011", iso=1)       # or sc.Model("rpr-2011", sc.Channel.GP_TO_KPLUS_LAMBDA)
>>> m.observable("totcs", wlab=np.linspace(1.0, 2.5, 5))      # micro-barn
"""
import os as _os
from pathlib import Path as _Path


def _find_share():
    here = _Path(__file__).resolve().parent
    for cand in (here / "share", here.parents[1] / "strangecalc-wrapper" / "share"):
        if (cand / "models").is_dir():
            return cand
    return None


_share = _find_share()
if _share is not None and not _os.environ.get("STRANGECALC_DATA"):
    # the C++ core reads this variable whenever it opens a model
    _os.environ["STRANGECALC_DATA"] = str(_share)

from . import data  # noqa: E402
from .enums import Channel, ElectroNorm  # noqa: E402
from .model import Model, available_models, available_channels, OBSERVABLES  # noqa: E402

__all__ = ["Model", "Channel", "ElectroNorm", "available_models", "available_channels", "OBSERVABLES", "data"]
__version__ = "11.0.1"
