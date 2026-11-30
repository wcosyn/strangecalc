#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Write strangecalc-wrapper/share/data/sources.csv: the publications behind the experimental datasets.

Every entry is fetched from INSPIRE-HEP (https://inspirehep.net, public API, no account) by its record number, so the
title, authors, journal reference, DOI and arXiv id come from the database, not from the old data files. The record numbers
below were found by searching INSPIRE for the journal reference or arXiv id quoted in a data file (or, where a file quotes
nothing, for the collaboration, year and reaction; see references.csv for which). Entries that have no INSPIRE record (theses,
unpublished data) are listed by hand in MANUAL.

  tools/fetch-sources.py          rewrite sources.csv (needs network access)

references.csv (dataset -> source key) is curated by hand; this tool does not touch it.
"""
import csv, json, subprocess, sys, time, urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "strangecalc-wrapper/share/data/sources.csv"

# key -> INSPIRE record number
SEEDS = {
    # photoproduction, K+Lambda / K+Sigma0
    "saphir98": 483236, "saphir03": 626695, "clas-cmu03": 619581, "clas05": 693404, "clas07-cxz": 732402,
    "clas09": 840934, "clas10": 857728, "spring8-03": 613016, "leps-sumihama06": 701097, "graal06": 747338,
    "graal08": 791418, "bonn78": 135345, "leps07": 756925, "slac69-t": 54849, "slac69-u": 54873, "slac79": 140543,
    "desy72": 75679,
    # photoproduction, K0Sigma+ and gamma n -> K+Sigma-
    "saphir99": 512574, "saphir05": 680746, "cbelsa07": 744724, "leps-kohri06": 709901, "clas10-kmsigma": 841145,
    "clas-carnahan03": 638165, "mami-aguar13": 1237227,
    # K electroproduction
    "cea72": 75506, "cornell74": 94698, "cornell77": 110317, "cornell77-sep": 4932, "jlab03": 601359, "jlab06": 732363,
    "clas08-ltprime": 778469, "clas10-coman": 837422, "clas09-pol": 818424, "clas13": 1205887, "clas14-induced": 1300687,
    # pion electroproduction
    "fpi-blok08": 796956, "fpi-tadevosyan07": 741461, "pict-horn08": 755628, "pict-qian10": 828324,
    "clas-avakian04": 670705, "clas-park13": 1117917, "desy-brauel79": 142872, "desy-ackermann78": 121358,
    "hermes08": 754622, "cea-brown73": 85267, "cornell-bebek74": 92999, "cornell-bebek76": 90952,
    "cornell-bebek76-lt": 110318, "cornell-bebek78": 120118,
}

# no INSPIRE record: (key, authors, title/description, year, status)
MANUAL = [
    ("cha-phd", "Cha, J.", "Ph.D. thesis on JLab experiment E91-016 (K electroproduction), as named in the data file", "2000", "thesis"),
    ("horn-phd", "Horn, T.", "Ph.D. thesis, University of Maryland (Fpi-2 data), as named in the data file", "2006", "thesis"),
    ("clas09-pho-private", "CLAS Collaboration", "Photon beam asymmetry data marked 'for our eyes only' (2009), unpublished", "2009", "unpublished"),
]

# INSPIRE lacks the journal reference for these records; it is taken from the DOI, which resolves to it
JOURNAL_OVERRIDE = {"leps07": ("Phys.Rev.C 76 042201", "2007")}

# INSPIRE records that are theses: key -> (journal column, year); INSPIRE lists the supervisor as a second author, so only
# the first name is kept
THESES = {"clas-carnahan03": ("Ph.D. thesis, Catholic University of America", "2003")}

FIELDS = ["key", "inspire", "authors", "title", "journal", "year", "doi", "arxiv", "status", "hepdata"]


def fetch(recid):
    url = f"https://inspirehep.net/api/literature/{recid}?fields=titles,authors,collaborations,arxiv_eprints,dois,publication_info,preprint_date,earliest_date"
    req = urllib.request.Request(url, headers={"User-Agent": "strangecalc-reference-lookup"})
    return json.load(urllib.request.urlopen(req, timeout=30))["metadata"]


def hepdata(recid):
    """The HEPData record of an INSPIRE record ("ins<recid>"), or "" when HEPData has none (checked by tools/check-hepdata.py)."""
    # through curl: HEPData answers Python's urllib with 403 Forbidden
    r = subprocess.run(["curl", "-sL", "-w", "\n%{http_code}", f"https://www.hepdata.net/record/ins{recid}?format=json"],
                       capture_output=True, text=True, check=True, timeout=120)
    body, _, code = r.stdout.rpartition("\n")
    if code == "404":
        return ""
    if code != "200":
        raise RuntimeError(f"HEPData answered {code} for ins{recid}")
    return f"ins{recid}" if json.loads(body).get("data_tables") else ""


def row(key, recid, m):
    names = [a["full_name"] for a in m.get("authors", [])]
    collab = (m.get("collaborations") or [{}])[0].get("value")
    if len(names) > 3:
        authors = f"{names[0]} et al."
    else:
        authors = "; ".join(names)
    if collab:
        authors += f" ({collab} Collaboration)"
    pi = next((p for p in m.get("publication_info", []) if p.get("journal_title")), {})
    journal = " ".join(str(x) for x in (pi.get("journal_title"), pi.get("journal_volume"), pi.get("artid") or pi.get("page_start")) if x)
    year = pi.get("year") or (m.get("earliest_date") or "")[:4]
    if key in JOURNAL_OVERRIDE:
        journal, year = JOURNAL_OVERRIDE[key]
    status = "published"
    if key in THESES:
        (journal, year), status, authors = THESES[key], "thesis", names[0]
    return {"key": key, "inspire": recid, "authors": authors, "title": m["titles"][0]["title"], "journal": journal,
            "year": year, "doi": (m.get("dois") or [{}])[0].get("value", ""),
            "arxiv": (m.get("arxiv_eprints") or [{}])[0].get("value", ""), "status": status, "hepdata": hepdata(recid)}


def main():
    rows = []
    for key, recid in SEEDS.items():
        try:
            rows.append(row(key, recid, fetch(recid)))
        except Exception as e:  # keep going; report at the end
            print(f"FAILED {key} ({recid}): {e}", file=sys.stderr)
            return 1
        time.sleep(0.3)
    for key, authors, title, year, status in MANUAL:
        rows.append({"key": key, "inspire": "", "authors": authors, "title": title, "journal": "", "year": year,
                     "doi": "", "arxiv": "", "status": status, "hepdata": ""})
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} sources to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
