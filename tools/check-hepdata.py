#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Compare the data files with the HEPData records of their papers.

For every dataset in share/data/references.csv whose paper has a HEPData record (column ``hepdata`` of sources.csv), the
record's tables are downloaded (cached in --cache) and every line of the data file is looked up in them: a line counts as
matched when a value on it and the number after it equal a HEPData value and its statistical or total (stat and sys in
quadrature) error, at the coarser of the two printed precisions. Unit conversions are tried too (x1, 1/(2 pi) for
dsigma/dOmega against dsigma/dcos, 1/1000 for mub against nb).

Headers and comment lines with three or more numbers count as unmatched lines, so a clean file can show a few. The result
is a screening: the curated verdict per dataset is the ``hepdata`` column of references.csv (see DATA_SOURCES.md), which
was set after looking at every unmatched line by hand.

    tools/check-hepdata.py [--cache DIR] [--only KEY] [--show N]
"""
import argparse, csv, io, math, re, subprocess, sys, tarfile, time, zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "strangecalc-wrapper/share/data"
NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")
SCALES = {"": 1.0, " (x 1/2pi)": 1 / (2 * math.pi), " (x 1/1000)": 1e-3}


def get(url):
    """Download through curl: HEPData answers Python's urllib with 403 Forbidden."""
    return subprocess.run(["curl", "-sfL", url], capture_output=True, check=True, timeout=300).stdout


def download(record, cache):
    """All tables of a HEPData record as {table name: csv text}, cached as the record's csv archive."""
    path = cache / f"{record}.archive"
    if not path.exists():
        path.write_bytes(get(f"https://www.hepdata.net/download/submission/{record}/csv"))
        time.sleep(0.5)
    blob = path.read_bytes()
    out = {}
    try:
        with tarfile.open(fileobj=io.BytesIO(blob)) as t:
            for m in t.getmembers():
                if m.name.endswith(".csv"):
                    out[Path(m.name).stem] = t.extractfile(m).read().decode("utf-8", "replace")
    except tarfile.ReadError:
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            for n in z.namelist():
                if n.endswith(".csv"):
                    out[Path(n).stem] = z.read(n).decode("utf-8", "replace")
    return out


def decimals(tok):
    m = re.match(r"^[-+]?\d*\.?(\d*)(?:[eE]([-+]?\d+))?$", tok)
    return len(m.group(1)) - (int(m.group(2)) if m.group(2) else 0)


def number(x):
    a, _, b = x.strip().partition(" TO ")
    try:
        return (float(a) + float(b)) / 2 if b else float(a)
    except ValueError:
        return None


def rows_of(text):
    """(value, stat error, total error, value as printed, stat as printed) for every dependent value of a table."""
    rows, header = [], None
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            header = None
            continue
        row = next(csv.reader([line]))
        if header is None:
            header = row
            continue
        iserr = [bool(re.match(r"(error|stat|sys)", h.strip(), re.I)) for h in header]
        for i in range(len(header) - 1):
            if iserr[i] or not iserr[i + 1] or i >= len(row) or number(row[i]) is None:
                continue
            v, j, errs = number(row[i]), i + 1, []
            while j < len(header) and j < len(row) and iserr[j]:
                if not header[j].strip().endswith("-"):
                    e = row[j].strip()
                    errs.append((abs(float(e[:-1])) / 100 * abs(v), e) if e.endswith("%") and e[:-1] else
                                (abs(number(e)), e) if number(e) is not None else (None, e))
                j += 1
            errs = [e for e in errs if e[0] is not None]
            if errs:
                rows.append((v, errs[0][0], math.sqrt(sum(e[0] ** 2 for e in errs)), row[i].strip(), errs[0][1]))
    return rows


def same(tok, x, printed=None, scale=1.0):
    """tok (file) equals x (HEPData, printed as `printed`) times scale, at the coarser of the two precisions."""
    tol = 0.5 * 10 ** (-decimals(tok))
    if printed and NUM.match(printed.lstrip("+-")):
        tol = max(tol, 0.5 * 10 ** (-decimals(printed.lstrip("+-"))) * scale)
    return abs(float(tok) - x * scale) <= tol + 1e-12


def compare(path, rows):
    """Number of data lines and, per unit scale, the lines whose value and error equal a HEPData row."""
    lines = [l for l in open(path, errors="replace") if len([t for t in re.split(r"[\s,;]+", l.strip()) if NUM.match(t)]) >= 3]
    result = {}
    for label, scale in SCALES.items():
        index = {}
        for r in rows:
            index.setdefault(round(r[0] * scale, 2), []).append(r)
        matched = []
        for l in lines:
            toks = [t for t in re.split(r"[\s,;]+", l.strip()) if NUM.match(t)]
            hit = False
            for i, tok in enumerate(toks[:-1]):
                key = round(float(tok), 2)
                for r in index.get(key, []) + index.get(round(key - 0.01, 2), []) + index.get(round(key + 0.01, 2), []):
                    if same(tok, r[0], r[3], scale) and float(tok) != 0 and (
                            same(toks[i + 1].lstrip("+-"), r[1], r[4], scale) or same(toks[i + 1].lstrip("+-"), r[2], r[4], scale)):
                        hit = True
                        break
                if hit:
                    break
            matched.append(hit)
        result[label] = matched
    return lines, result


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cache", type=Path, default=ROOT / "build-hepdata-cache")
    ap.add_argument("--only", help="source key (sources.csv) to check")
    ap.add_argument("--show", type=int, default=0, help="print up to N unmatched lines per dataset")
    a = ap.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    sources = {r["key"]: r for r in csv.DictReader(open(DATA / "sources.csv", encoding="utf-8"))}
    refs = list(csv.DictReader(open(DATA / "references.csv", encoding="utf-8")))
    tables = {}
    for r in refs:
        keys = [k for k in r["source"].split(";") if sources[k].get("hepdata") and (not a.only or k == a.only)]
        if not keys:
            continue
        rows = []
        for k in keys:
            if k not in tables:
                tables[k] = [row for t in download(sources[k]["hepdata"], a.cache).values() for row in rows_of(t)]
            rows += tables[k]
        files = [p for sub in ("photo", "electro", "radcap") for p in [DATA / sub / f"iso.{r['iso']}" / r["file"]] if p.is_file()]
        for path in files:
            lines, res = compare(path, rows)
            label = max(res, key=lambda s: sum(res[s]))
            n, m = len(lines), sum(res[label])
            print(f"iso {r['iso']:>2} {r['id']:>4} {r['file']:42s} {r['source']:24s} {m:5d}/{n:<5d} lines matched{label}"
                  f"   [curated: {r.get('hepdata') or '-'}]")
            shown = 0
            for l, ok in zip(lines, res[label]):
                if not ok and shown < a.show:
                    print("      unmatched:", l.rstrip()[:110])
                    shown += 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
