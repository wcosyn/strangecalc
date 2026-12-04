# SPDX-License-Identifier: GPL-2.0-or-later
"""Experimental datasets shipped with strangecalc (about 220 legacy text files).

The files come in many formats; they are read by the library's own importers, so the numbers are
exactly what the original ``TDataset`` and the fits used. Kinematic columns are returned in GeV
(and GeV^2); cross sections stay in microbarn.

>>> import strangecalc as sc
>>> sc.data.catalogue(1)[:2]
>>> ds = sc.data.load(1, 102)       # SAPHIR 1998 total cross section for p(g,K+)Lambda
>>> ds.wlab, ds.amplitude, ds.error

The channel (``iso``) can be a number, a :class:`strangecalc.Channel` or its name, and a dataset can be found by words of its
description instead of its number:

>>> sc.data.catalogue(sc.Channel.GP_TO_KPLUS_LAMBDA, match="saphir 98")
>>> ds = sc.data.load("K+Lambda", "saphir 98 tot")        # the same dataset as load(1, 102)
"""
from __future__ import annotations

import csv
import functools
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

from . import _core
from .enums import Channel, channel_number
from .model import _share_dir

# first valid dataset number of each isospin channel (the importer menu needs one to print itself)
_FIRST_ID = {1: 101, 2: 101, 3: 101, 4: 101, 5: 101, 6: 101, 8: 801, 10: 1001}
ISOSPIN_CHANNELS = tuple(_FIRST_ID)

_KINEMATIC = {"wlab": 1e3, "wcm": 1e3, "klab": 1e3, "kcm": 1e3, "pk": 1e3, "pklab": 1e3,
              "w": 1e3, "s": 1e6, "t": 1e6, "u": 1e6, "qsquared": 1e6, "costhkcm": 1.0}


# Menu entries the original importer cannot load either (its dataset 129, "forward clas '03 (cos > 0.0)
# rec. asym.", is listed but selects no file); they are left out of the catalogue.
_UNLOADABLE = {(1, 129), (2, 129)}


_ARXIV = re.compile(r"arxiv[^\n]{0,30}?(\d{4}\.\d{4,5}|[a-z-]+/\d{7})", re.I)
_JOURNAL = re.compile(r"(?:Phys\.?\s*Rev\.?\s*(?:Lett\.?)?\s*[A-D]?\s*\d+|Phys\.?\s*Lett\.?\s*[A-Z]?\s*\d+"
                      r"|P\.?R\.?L?\.?\s*[A-D]?\s*\d+|Eur\.?\s*Phys\.?\s*J\.?\s*[A-Z]?\s*\d+"
                      r"|Nucl\.?\s*Phys\.?\s*[A-Z]?\s*\d+|Z\.?\s*Phys)[^\n]{0,30}")


def _reference(path: str) -> Dict[str, Optional[str]]:
    """Fallback for datasets that are not in references.csv: paper reference scraped from the legacy data file's text.

    The files have no common header format, so this finds an arXiv id and/or a journal citation
    anywhere in the file; either entry is ``None`` when the file does not mention one (about 40 %).
    """
    try:
        text = Path(path).read_text(errors="replace")
    except OSError:
        text = ""
    ax = _ARXIV.search(text)
    jr = _JOURNAL.search(text)
    return {"arxiv": ax.group(1) if ax else None, "journal": " ".join(jr.group(0).split()) if jr else None}


@functools.lru_cache(maxsize=1)
def _tables():
    """The curated publication tables shipped next to the data files: ``sources.csv`` (one row per paper, fetched from
    INSPIRE-HEP by ``tools/fetch-sources.py``) and ``references.csv`` (which dataset comes from which paper)."""
    root = _share_dir() / "data"
    try:
        with open(root / "sources.csv", newline="", encoding="utf-8") as f:
            sources = {r["key"]: r for r in csv.DictReader(f)}
        with open(root / "references.csv", newline="", encoding="utf-8") as f:
            refs = {(int(r["iso"]), int(r["id"])): r for r in csv.DictReader(f)}
    except OSError:
        return {}, {}
    return sources, refs


def sources() -> Dict[str, Dict[str, str]]:
    """The publications the datasets come from: ``key -> {authors, title, journal, year, doi, arxiv, inspire, status, hepdata}``.

    ``status`` is ``published``, ``thesis``, ``unpublished`` or ``unknown`` (source still to be identified); ``hepdata`` is the
    paper's HEPData record (``ins<number>``, https://www.hepdata.net/record/ins<number>) or empty when there is none."""
    return {k: dict(v) for k, v in _tables()[0].items()}


def _curated_reference(iso: int, id: int) -> Optional[Dict[str, object]]:
    src, refs = _tables()
    row = refs.get((iso, id))
    if row is None:
        return None
    keys = row["source"].split(";")
    first = src[keys[0]]
    return {"arxiv": first["arxiv"] or None, "journal": first["journal"] or None, "doi": first["doi"] or None,
            "title": first["title"] or None, "authors": first["authors"] or None, "year": first["year"] or None,
            "status": first["status"], "sources": keys, "basis": row["basis"], "note": row["note"] or None,
            "hepdata": [f"https://www.hepdata.net/record/{src[k]['hepdata']}" for k in keys if src[k].get("hepdata")],
            "hepdata_check": row.get("hepdata") or None, "hepdata_tables": row.get("hepdata_tables") or None}


def _locate(name: str, iso: int) -> str:
    """Path of a data file given the bare file name the importer reports."""
    root = _share_dir() / "data"
    for sub in ("photo", "electro", "radcap", "deuteron"):
        p = root / sub / f"iso.{iso}" / name
        if p.is_file():
            return str(p)
    hits = list(root.rglob(name))
    return str(hits[0]) if hits else name


def _folder() -> str:
    return str(_share_dir() / "data") + "/"


@dataclass(frozen=True)
class DatasetInfo:
    id: int
    iso: int
    description: str

    def __str__(self):
        return f"{self.id}: {self.description}"

    @property
    def channel(self) -> Channel:
        """The isospin channel as a :class:`strangecalc.Channel`."""
        return Channel(self.iso)

    def load(self) -> "Dataset":
        """Read this dataset (``strangecalc.data.load(info.iso, info.id)``)."""
        return load(self.iso, self.id)


def catalogue(iso, match: Optional[str] = None) -> List[DatasetInfo]:
    """The datasets available for an isospin channel (see ``strangecalc.Model`` for the channels).

    ``iso`` is the channel number, a :class:`strangecalc.Channel` or its name. With ``match`` only the datasets are listed whose
    description contains all the words of ``match`` (case does not matter): ``catalogue("K+Lambda", match="clas 09")``.
    """
    iso = channel_number(iso)
    if iso not in _FIRST_ID:
        raise ValueError(f"no datasets for iso={iso}; channels with data: {ISOSPIN_CHANNELS}")
    menu = _core.dataset_menu(iso, _FIRST_ID[iso], _folder())
    entries, current = [], None
    for line in menu.splitlines():
        m = re.match(r"\s*\((\d+)\)\s*-->\s*(.*)", line)
        if m:
            current = [int(m.group(1)), m.group(2)]
            entries.append(current)
        elif current is not None and line.startswith(("\t", " ")) and line.strip():
            current[1] += " " + line
        else:
            current = None
    out = [DatasetInfo(i, iso, " ".join(d.replace("--", " ").split()))
           for i, d in entries if (iso, i) not in _UNLOADABLE]
    if match:
        words = match.lower().split()
        out = [d for d in out if all(w in d.description.lower() for w in words)]
    return out


@dataclass
class Dataset:
    """One experimental dataset: parallel arrays over data points."""
    id: int
    iso: int
    description: str
    file: str
    reaction: str                 # "photo", "electro" or "kaoncapture"
    observable: np.ndarray        # observable name of each point (str)
    amplitude: np.ndarray         # measured value
    error: np.ndarray             # total uncertainty
    physical: np.ndarray          # bool: point inside the physical region
    meta: Dict[str, object] = field(default_factory=dict)
    kin: Dict[str, np.ndarray] = field(default_factory=dict)
    # the paper: arxiv, journal, doi, title, authors, year, status, sources (keys, see sources()), basis, note, hepdata
    # (basis: "file" = named in the data file, "inferred" = from the description, "proposed"/"unknown" = to confirm;
    # hepdata: URLs of the papers' HEPData records; hepdata_check: how the file compares with them, see DATA_SOURCES.md:
    # "equal", "equal-partial", "equal-converted", "approximate", "differs", or None when there is no record;
    # hepdata_tables: the tables of the record that hold this dataset, e.g. "ins701097 Tables 7, 9-14")
    reference: Dict[str, object] = field(default_factory=dict)

    @property
    def channel(self) -> Channel:
        """The isospin channel as a :class:`strangecalc.Channel`."""
        return Channel(self.iso)

    def __getattr__(self, name):
        kin = self.__dict__.get("kin", {})
        if name in kin:
            return kin[name]
        raise AttributeError(name)

    def __len__(self):
        return len(self.amplitude)

    def __repr__(self):
        return (f"Dataset({self.id}: {self.description!r}, iso={self.iso}, {len(self)} points, "
                f"observables={sorted(set(self.observable))})")

    @property
    def observables(self) -> List[str]:
        return sorted(str(o) for o in set(self.observable))

    def select(self, observable: Optional[str] = None, mask=None) -> "Dataset":
        """Subset by observable name and/or boolean mask."""
        keep = np.ones(len(self), bool)
        if observable is not None:
            keep &= self.observable == observable
        if mask is not None:
            keep &= np.asarray(mask, bool)
        return Dataset(self.id, self.iso, self.description, self.file, self.reaction,
                       self.observable[keep], self.amplitude[keep], self.error[keep], self.physical[keep],
                       dict(self.meta), {k: v[keep] for k, v in self.kin.items()}, dict(self.reference))

    def to_dict(self) -> Dict[str, np.ndarray]:
        out = {"observable": self.observable, "amplitude": self.amplitude, "error": self.error}
        out.update(self.kin)
        return out

    def to_frame(self):
        """A pandas DataFrame (pandas is optional)."""
        import pandas as pd
        return pd.DataFrame(self.to_dict())

    def predict(self, model) -> np.ndarray:
        """Evaluate ``model`` (a :class:`strangecalc.Model`) at the kinematics of every data point.

        Differential cross sections use the angular differential the dataset was published in
        (``dsigma/dOmega`` or ``dsigma/dt``).
        """
        if self.reaction == "kaoncapture":
            raise NotImplementedError("kaon capture is not supported")
        if self.meta.get("ds_du"):
            raise NotImplementedError("dsigma/du datasets are not supported")
        out = np.full(len(self), np.nan)
        diff = "t" if self.meta.get("ds_dt") else "Omega"
        for obs in self.observables:
            sel = self.observable == obs
            if self.reaction == "photo":
                kwargs = dict(wlab=self.kin["wlab"][sel], costhkcm=self.kin["costhkcm"][sel])
            else:
                kwargs = dict(w=self.kin["w"][sel], costhkcm=self.kin["costhkcm"][sel],
                              qsquared=self.kin["qsquared"][sel])
                if self.meta.get("beam_energy_given"):
                    kwargs["beam_energy"] = self.meta["beam_energy"] / 1e3
                else:
                    kwargs["epsilon"] = self.meta["epsilon"]
            out[sel] = model.observable(obs, ang_diff=diff, **kwargs)
        return out

    def chi2(self, model) -> float:
        """Plain chi^2 of the model against the physical points of this dataset."""
        pred = self.predict(model)
        ok = self.physical & np.isfinite(pred) & (self.error > 0)
        return float(np.sum(((pred[ok] - self.amplitude[ok]) / self.error[ok]) ** 2))


def load(iso, id) -> Dataset:
    """Read one dataset of an isospin channel by its number (see :func:`catalogue`).

    ``iso`` is the channel number, a :class:`strangecalc.Channel` or its name. ``id`` is the dataset number, or words of its
    description that select exactly one dataset of the channel (``load("K+Lambda", "saphir 98 tot")``); a number given as text is
    a number.
    """
    iso = channel_number(iso)
    if isinstance(id, str):
        if id.strip().isdigit():
            id = int(id)
        else:
            found = catalogue(iso, match=id)
            if len(found) != 1:
                raise ValueError(
                    f"{id!r} matches {len(found)} datasets of iso={iso}"
                    + (":\n  " + "\n  ".join(map(str, found[:12])) + ("\n  ..." if len(found) > 12 else "") if found
                       else f"; see strangecalc.data.catalogue({iso})"))
            id = found[0].id
    info = {d.id: d for d in catalogue(iso)}
    if id not in info:
        raise ValueError(f"unknown dataset {id} for iso={iso}; see strangecalc.data.catalogue({iso})")
    try:
        raw = _core.load_dataset(iso, id, _folder())
    except UnicodeDecodeError as e:         # a damaged file: the C++ importers return text that is not valid UTF-8
        raise ValueError(f"dataset {id} of iso={iso} ({info[id].description}) is damaged: {e.reason}") from None
    kin = {k: np.asarray(raw[k]) / f for k, f in _KINEMATIC.items()}
    meta = {k: raw[k] for k in ("ds_dt", "ds_du", "epsilon", "beam_energy", "beam_energy_given", "cs_convention")
            if k in raw}
    return Dataset(id, iso, info[id].description, raw["file"], raw["reaction"],
                   np.array(raw["observable"]), np.asarray(raw["amplitude"]), np.asarray(raw["error"]),
                   np.asarray(raw["physical"]) > 0.5, meta, kin,
                   _curated_reference(iso, id) or _reference(_locate(raw["file"], iso)))
