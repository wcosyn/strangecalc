# SPDX-License-Identifier: GPL-2.0-or-later
"""The calculator: evaluate a strangecalc model at explicit kinematic points."""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np

from . import _core
from .enums import Channel, ElectroNorm, channel_number

# --- observables ------------------------------------------------------------------------------
_AMPLITUDES = [f"{p}{i}_{c}" for p in "ah" for i in range(1, 5) for c in "RI"]
_PHOTO = ["totcs", "diffcs", "S", "T", "P", "E", "F", "G", "H",
          "C_x", "C_z", "O_x", "O_z", "C_xp", "C_zp", "O_xp", "O_zp",
          "T_x", "T_z", "L_x", "L_z", "T_xp", "T_zp", "L_xp", "L_zp"] + _AMPLITUDES
# totcs and diffcs are not implemented for electroproduction (the library exits with "Observable of type ... not implemented")
_ELECTRO = ["diff_l", "diff_t", "diff_t+l", "diff_tl_unpol", "diff_tt_unpol",
            "diff_tl_epol", "diff_tt_epol", "induced_pol_y", "induced_pol_n",
            "transf_pol_x", "transf_pol_z", "transf_pol_l", "transf_pol_t"]
OBSERVABLES = {"photo": tuple(_PHOTO), "electro": tuple(_ELECTRO)}

# --- kinematic variables: name -> (position, unit factor to MeV or MeV^2) ----------------------------
_ENERGY = {"w": 1e3, "wlab": 1e3, "wcm": 1e3, "s": 1e6}
_ANGLE = {"costhkcm": 1.0, "t": 1e6, "u": 1e6}   # t and u are the (negative) Mandelstam variables
_ISO_DIR = {1: "1+4", 2: "2+6", 3: "3+5", 8: "8+10", 10: "8+10"}
_INCOMPLETE = "give exactly one energy variable ({}) and, except for totcs, one angle ({})"


def _share_dir() -> Path:
    d = os.environ.get("STRANGECALC_DATA")
    if not d:
        raise RuntimeError("strangecalc data directory not found; set STRANGECALC_DATA")
    return Path(d)


def available_models() -> dict:
    """Map model name -> sorted isospin channels with a parameter set on disk."""
    out = {}
    for d in sorted((_share_dir() / "models").iterdir()):
        isos = []
        for iso, sub in _ISO_DIR.items():
            sub = "1" if d.name == "VR-2014" and iso == 1 else sub
            if (d / f"iso{sub}" / "init" / "fit_specification").is_file():
                isos.append(iso)
        if isos:
            out[d.name] = sorted(set(isos))
    return out


def available_channels(name: str = None):
    """The isospin channels with a parameter set, as :class:`Channel` members (they compare equal to the plain ``iso`` numbers).

    Without a name: a dict model name -> list of channels (the names of :func:`available_models`); with the name of a model: its list.
    """
    models = {m: [Channel(i) for i in isos] for m, isos in available_models().items()}
    if name is None:
        return models
    if name not in models:
        raise ValueError(f"unknown model {name!r}; available: {sorted(models)}")
    return models[name]


class Model:
    """A strangecalc model for one isospin channel.

    Parameters
    ----------
    name : str
        Parameter set, e.g. ``"rpr-2011"``, ``"rpr-2007"``, ``"regge-2011"``, ``"VR-2014"``
        (see :func:`available_models`).
    iso : int, Channel or str
        Isospin channel: 1 = p(g,K+)Lambda, 2 = p(g,K+)Sigma0, 3 = p(g,K0)Sigma+,
        8 = p(g,pi+)n, 10 = n(g,pi-)p. A number, a :class:`Channel` (``Channel.GP_TO_KPLUS_LAMBDA``) or its name as a string
        (``"K+Lambda"``, ``"p(g,K+)Lambda"``, see :meth:`Channel.parse`) all mean the same.
    channel : int, Channel or str
        The same as ``iso``, as a keyword; give one of the two.
    pure_background : bool
        Use the background-only version (no resonances) where one exists.
    reaction : {"photo", "electro"}
    ang_diff : {"Omega", "t"}
        Angular differential of cross sections: per solid angle (microbarn/sr) or per t (microbarn/GeV^2).
    elec_norm : int, ElectroNorm or str
        Electroproduction cross-section convention: 0 (``ElectroNorm.NO_SQRT2``) or 1 (``ElectroNorm.WITH_SQRT2``), as in the
        web calculator. It changes only ``diff_tl_unpol`` and ``diff_tl_epol`` (by a factor √2).

    The attributes are ``iso`` (the number), ``channel`` (the :class:`Channel`) and ``elec_norm`` (the number).
    """

    def __init__(self, name: str, iso=None, *, channel=None, pure_background: bool = False,
                 reaction: str = "photo", ang_diff: str = "Omega", elec_norm=0):
        if iso is None and channel is None:
            raise TypeError("Model() needs a channel: give iso=... or channel=... (a number, a Channel or a name)")
        if iso is not None and channel is not None:
            raise TypeError("give iso or channel, not both")
        iso = channel_number(iso if iso is not None else channel)
        elec_norm = int(ElectroNorm.parse(elec_norm))
        if iso not in _ISO_DIR:
            raise ValueError(f"iso must be one of {sorted(_ISO_DIR)} "
                             f"({', '.join(f'{i} = {Channel(i).label}' for i in sorted(_ISO_DIR))})")
        if reaction not in ("photo", "electro"):
            raise ValueError("reaction must be 'photo' or 'electro'")
        if ang_diff not in ("Omega", "t"):
            raise ValueError("ang_diff must be 'Omega' or 't'")
        sub = "1" if name == "VR-2014" and iso == 1 else _ISO_DIR[iso]
        folder = name + ("-background" if pure_background else "")
        spec = _share_dir() / "models" / folder / f"iso{sub}" / "init" / "fit_specification"
        if not spec.is_file():
            raise ValueError(f"no parameter set for model={name!r} iso={iso}"
                             f"{' (pure background)' if pure_background else ''}; "
                             f"available: {available_models()}")
        self.name, self.iso, self.pure_background = name, iso, pure_background
        self.channel = Channel(iso)
        self.reaction, self.ang_diff, self.elec_norm = reaction, ang_diff, elec_norm
        self._core = _core.Model(str(spec), iso)

    def __repr__(self):
        return (f"Model({self.name!r}, channel=Channel.{self.channel.name}, reaction={self.reaction!r}"
                f"{', pure_background=True' if self.pure_background else ''})")

    def observable(self, observable: str, *, beam_energy=None, epsilon=None, qsquared=0.0,
                   ang_diff=None, **kinematics):
        """Evaluate one observable.

        Kinematic variables are given as keyword arguments (numbers or numpy arrays, broadcast
        against each other): one energy variable out of ``w``, ``wlab``, ``wcm`` (GeV) or ``s`` (GeV^2),
        one angle out of ``costhkcm``, ``t`` or ``u`` (GeV^2, negative), and ``qsquared`` (GeV^2,
        default 0 for a real photon). ``totcs`` needs no angle.

        For electroproduction, observables that depend on the lepton kinematics (``diff_t+l``, the
        polarizations) need ``epsilon`` (virtual-photon polarization) or ``beam_energy`` (GeV).

        ``ang_diff`` overrides the model's angular differential for this call.

        Returns an array with the broadcast shape, NaN where the point is kinematically unphysical.
        Units: cross sections in microbarn (per sr or per GeV^2), amplitudes in the code's native units.
        """
        electro = self.reaction == "electro"
        if observable not in OBSERVABLES[self.reaction]:
            raise ValueError(f"unknown {self.reaction} observable {observable!r}; "
                             f"choose from {OBSERVABLES[self.reaction]}")
        energy = [k for k in kinematics if k in _ENERGY]
        angle = [k for k in kinematics if k in _ANGLE]
        extra = set(kinematics) - set(energy) - set(angle)
        if extra or len(energy) != 1 or len(angle) > 1 or (not angle and observable != "totcs"):
            raise ValueError(_INCOMPLETE.format(", ".join(_ENERGY), ", ".join(_ANGLE))
                             + (f"; unexpected: {sorted(extra)}" if extra else ""))
        if beam_energy is not None and epsilon is not None:
            raise ValueError("give epsilon or beam_energy, not both")
        e_name, a_name = energy[0], (angle[0] if angle else "costhkcm")
        e_val = np.asarray(kinematics[e_name], dtype=float) * _ENERGY[e_name]
        a_val = np.asarray(kinematics[a_name] if angle else 0.0, dtype=float) * _ANGLE[a_name]
        q_val = np.asarray(qsquared, dtype=float) * 1e6
        b_val = np.asarray(np.nan if beam_energy is None else beam_energy, dtype=float) * 1e3
        p_val = np.asarray(np.nan if epsilon is None else epsilon, dtype=float)
        e_val, a_val, q_val, b_val, p_val = np.broadcast_arrays(e_val, a_val, q_val, b_val, p_val)
        shape = e_val.shape
        result = self._core.calculate(
            f"{e_name}:{a_name}:qsquared",
            np.ascontiguousarray(e_val).ravel(), np.ascontiguousarray(a_val).ravel(),
            np.ascontiguousarray(q_val).ravel(), observable, electro, (ang_diff or self.ang_diff) == "Omega",
            self.elec_norm, np.ascontiguousarray(b_val).ravel(), np.ascontiguousarray(p_val).ravel())
        return result.reshape(shape)

    def table(self, observables, **kwargs) -> dict:
        """Several observables at the same points: ``{name: array}``."""
        return {obs: self.observable(obs, **kwargs) for obs in observables}


def run_cli(arguments: str) -> str:
    """Run the original ``strangeCalculator`` engine on a command-line argument string (testing aid)."""
    return _core.run_cli(arguments)
