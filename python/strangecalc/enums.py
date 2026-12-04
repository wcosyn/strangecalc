# SPDX-License-Identifier: GPL-2.0-or-later
"""Names for the numeric codes of the library: the isospin channel (``iso``) and the electroproduction convention (``elec_norm``).

The numbers are the library's own (and those of the 2014 command-line program). Both enums are ``IntEnum``s, so a number works wherever
a name does, ``Channel.GP_TO_KPLUS_LAMBDA == 1``, and the names are just a readable way to write the same thing:

>>> import strangecalc as sc
>>> sc.Model("rpr-2011", sc.Channel.GP_TO_KPLUS_LAMBDA)      # the same as sc.Model("rpr-2011", iso=1)
>>> sc.Model("rpr-2011", channel="K+Lambda")                 # names and labels work as strings, too
"""
from __future__ import annotations

import enum
import numbers
import re

# target, meson, outgoing baryon (the library's numbering, see TKinematics::ChangeIsospinChannel)
_PARTS = {
    1: ("p", "K⁺", "Λ"), 2: ("p", "K⁺", "Σ⁰"), 3: ("p", "K⁰", "Σ⁺"),
    4: ("n", "K⁰", "Λ"), 5: ("n", "K⁰", "Σ⁰"), 6: ("n", "K⁺", "Σ⁻"),
    7: ("p", "π⁰", "p"), 8: ("p", "π⁺", "n"), 9: ("n", "π⁰", "n"), 10: ("n", "π⁻", "p"),
    11: ("p", "K⁻", "Λ"), 12: ("p", "K⁻", "Σ⁰"),
}

_ASCII = str.maketrans({"γ": "g", "⁺": "+", "⁻": "-", "⁰": "0", "−": "-", "′": "'"})
_GREEK = (("Λ", "Lambda"), ("Σ", "Sigma"), ("π", "pi"))


def _ascii(text: str) -> str:
    text = text.translate(_ASCII)
    for g, name in _GREEK:
        text = text.replace(g, name)
    return text


def _key(text: str) -> str:
    """Normal form for comparing names: ASCII, lower case, without spaces, underscores, brackets, commas, dots and primes."""
    text = _ascii(text).replace("→", "->").lower()
    return re.sub(r"[\s_()\[\],.'’]+", "", text)


class Channel(enum.IntEnum):
    """The isospin channels (reactions) of the library: the number is ``iso`` in the Python package, the API and the command line.

    ``GP`` and ``GN`` are a photon on a proton or neutron. Kaon production is 1 to 6, pion production 7 to 10; 11 and 12 are the
    kaon-capture reactions of the library (not available in the Python package). Not every channel has a model or data: see
    :func:`strangecalc.available_channels` and ``strangecalc.data.ISOSPIN_CHANNELS``.
    """
    GP_TO_KPLUS_LAMBDA = 1          # gamma p -> K+ Lambda
    GP_TO_KPLUS_SIGMA0 = 2          # gamma p -> K+ Sigma0
    GP_TO_K0_SIGMAPLUS = 3          # gamma p -> K0 Sigma+
    GN_TO_K0_LAMBDA = 4             # gamma n -> K0 Lambda
    GN_TO_K0_SIGMA0 = 5             # gamma n -> K0 Sigma0
    GN_TO_KPLUS_SIGMAMINUS = 6      # gamma n -> K+ Sigma-
    GP_TO_PI0_P = 7                 # gamma p -> pi0 p
    GP_TO_PIPLUS_N = 8              # gamma p -> pi+ n
    GN_TO_PI0_N = 9                 # gamma n -> pi0 n
    GN_TO_PIMINUS_P = 10            # gamma n -> pi- p
    KMINUS_P_TO_G_LAMBDA = 11       # K- p -> gamma Lambda
    KMINUS_P_TO_G_SIGMA0 = 12       # K- p -> gamma Sigma0

    @property
    def target(self) -> str:
        """The target nucleon, ``"p"`` or ``"n"``."""
        return _PARTS[self.value][0]

    @property
    def label(self) -> str:
        """The reaction as written in the papers and on the web page, e.g. ``p(γ,K⁺)Λ``."""
        t, m, b = _PARTS[self.value]
        return f"{t}(K⁻,γ){b}" if self.value >= 11 else f"{t}(γ,{m}){b}"

    @property
    def ascii_label(self) -> str:
        """:attr:`label` in ASCII, e.g. ``p(g,K+)Lambda``."""
        return _ascii(self.label)

    @property
    def reaction(self) -> str:
        """The reaction as an equation, e.g. ``γ p → K⁺ Λ``."""
        t, m, b = _PARTS[self.value]
        return f"K⁻ {t} → γ {b}" if self.value >= 11 else f"γ {t} → {m} {b}"

    @classmethod
    def parse(cls, value) -> "Channel":
        """The channel for a number, a :class:`Channel` or a string.

        A string is a member name (``"GP_TO_KPLUS_LAMBDA"``), a short name (``"K+Lambda"``, ``"pi+n"``), a label (``"p(γ,K⁺)Λ"`` or
        ``"p(g,K+)Lambda"``), the reaction (``"γ p → K⁺ Λ"``) or a number as text; case, spaces and underscores do not matter.
        """
        if isinstance(value, cls):
            return value
        if isinstance(value, numbers.Integral):
            try:
                return cls(int(value))
            except ValueError:
                raise ValueError(f"unknown isospin channel {int(value)}; {_choices()}") from None
        if isinstance(value, str):
            key = _key(value)
            if key.isdigit():
                return cls.parse(int(key))
            try:
                return _CHANNEL_LOOKUP[key]
            except KeyError:
                raise ValueError(f"unknown channel {value!r}; {_choices()}") from None
        raise TypeError(f"a channel is a number, a Channel or a name, not {type(value).__name__}")


def _short(channel: Channel) -> str:
    t, m, b = _PARTS[channel.value]
    return _ascii(m + b)


_CHANNEL_LOOKUP: dict = {}
for _c in Channel:
    _names = [_c.name, _c.label, _c.ascii_label, _c.reaction]
    if _c.value < 11:
        _names.append(_short(_c))            # K+Lambda, pi+n, ...: unique among the production channels
    for _n in _names:
        _k = _key(_n)
        if _CHANNEL_LOOKUP.setdefault(_k, _c) is not _c:
            raise RuntimeError(f"channel name {_n!r} is ambiguous")      # checked when the module is imported


def _choices() -> str:
    return "use a number or a name:\n" + "\n".join(f"  {int(c):2d}  {c.name:24s} {c.label}" for c in Channel)


def channel_number(value) -> int:
    """The ``iso`` number of an int, a :class:`Channel` or a name. A plain number is returned as it is, without checking that the
    library knows the channel: callers do that with their own messages."""
    if isinstance(value, Channel):
        return int(value)
    if isinstance(value, numbers.Integral):
        return int(value)
    if isinstance(value, str):
        return int(Channel.parse(value))
    raise TypeError(f"a channel is a number, a Channel or a name, not {type(value).__name__}")


class ElectroNorm(enum.IntEnum):
    """The two conventions of the electroproduction cross sections (``elec_norm``; the radio buttons of the web page).

    They differ by the prefactor of the longitudinal-transverse interference terms: ``diff_tl_unpol`` and ``diff_tl_epol`` are √2 larger
    with ``NO_SQRT2`` than with ``WITH_SQRT2``; every other observable (σ_L, σ_T, σ_TT, the polarizations, ...) is the same in both.
    """
    NO_SQRT2 = 0           # prefactor sqrt(eps (1 ± eps))
    WITH_SQRT2 = 1         # prefactor sqrt(2 eps (1 ± eps)), the usual form

    @classmethod
    def parse(cls, value) -> "ElectroNorm":
        """The convention for 0 or 1, an :class:`ElectroNorm` or a name (``"with_sqrt2"``; case and underscores do not matter)."""
        if isinstance(value, cls):
            return value
        if isinstance(value, numbers.Integral) and int(value) in (0, 1):
            return cls(int(value))
        if isinstance(value, str):
            key = _key(value)
            if key in ("0", "1"):
                return cls(int(key))
            for member in cls:
                if _key(member.name) == key:
                    return member
        raise ValueError(f"unknown electroproduction convention {value!r}; use 0 or 1, or "
                         + " or ".join(f"ElectroNorm.{m.name}" for m in cls))
