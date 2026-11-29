#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Mutation fuzzer for the file readers: the experimental datasets and the model parameter files.

Each mutant replaces ONE file of a symlink copy of the share directory by a damaged version (truncated, a line deleted or
duplicated, a number replaced by nan/inf/huge, a very long token, flipped bytes, CRLF line ends, ...) and loads it in a CHILD
process with a timeout and a memory limit. A reader may accept the file or reject it with the library's own error (exit status 1 and
an "ERROR"/"Error" message). Everything else is a finding: a crash (signal), a sanitizer report, a hang (timeout), a memory blow-up,
or an unexpected Python exception.

The parent uses only the standard library; everything that touches strangecalc runs in children, so the tool works with a
module built with the sanitizers too (see tools/run-sanitizers.sh):

    tools/fuzz-readers.py --target data  --mutants 9 --jobs 4                  # release build: hangs, crashes, memory
    tools/fuzz-readers.py --target models --mutants 9 --jobs 4 --sanitizers    # needs the sanitizer build installed

usage: fuzz-readers.py --target {data,models} [--mutants N] [--seed S] [--jobs J] [--timeout SEC] [--memory-mb MB]
                       [--sanitizers] [--only SUBSTRING] [--keep DIR]
Exit status 0 if every mutant was accepted or cleanly rejected, 1 otherwise.
"""
import argparse, collections, concurrent.futures, json, os, random, re, resource, shutil, subprocess, sys, tempfile
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--target", choices=("data", "models"), required=True)
ap.add_argument("--mutants", type=int, default=9, help="mutants per file (kinds are cycled so that few mutants still cover all of them)")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--jobs", type=int, default=4)
ap.add_argument("--timeout", type=float, default=20.0, help="seconds before a child counts as hung")
ap.add_argument("--memory-mb", type=int, default=4096, help="address-space limit of a child (ignored with --sanitizers)")
ap.add_argument("--sanitizers", action="store_true", help="children preload the AddressSanitizer/UBSan runtimes")
ap.add_argument("--only", default="", help="only files whose path contains this text")
ap.add_argument("--keep", default="", help="directory to copy the mutated files that caused findings to")
opts = ap.parse_args()

SHARE = Path(os.environ.get("STRANGECALC_DATA") or Path(__file__).resolve().parents[1] / "strangecalc-wrapper" / "share")

def child_env(share):
    env = {**os.environ, "STRANGECALC_DATA": str(share)}
    if opts.sanitizers:
        pre = subprocess.run(["bash", "-c", "echo $(gcc -print-file-name=libasan.so) $(gcc -print-file-name=libubsan.so)"],
                             capture_output=True, text=True).stdout.strip()
        env.update(LD_PRELOAD=pre, ASAN_OPTIONS="detect_leaks=0", UBSAN_OPTIONS="print_stacktrace=1")
    return env

def limit_memory():
    if not opts.sanitizers:
        mb = opts.memory_mb * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (mb, mb))
    os.setsid()

def child(code, args, share, timeout):
    return subprocess.run([sys.executable, "-c", code, *args], capture_output=True, text=True, errors="replace",
                          env=child_env(share), timeout=timeout, preexec_fn=limit_memory)

# ---- mutations ----------------------------------------------------------------------------------------------------------------
NUMBER = re.compile(rb"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")
BAD_NUMBERS = [b"nan", b"inf", b"-inf", b"-1", b"0", b"1e999", b"99999999999999999999", b"-0.0", b"1e-999", b"abc"]
KINDS = ["truncate", "delete line", "duplicate line", "bad number", "long token", "flip bytes", "trailing lines", "empty", "crlf"]

def mutate(data: bytes, rng: random.Random, kind: str) -> bytes:
    lines = data.split(b"\n")
    if kind == "truncate":
        return data[: rng.randrange(0, max(1, len(data)))]
    if kind == "delete line":
        if len(lines) > 1: del lines[rng.randrange(len(lines))]
        return b"\n".join(lines)
    if kind == "duplicate line":
        i = rng.randrange(len(lines)); lines.insert(i, lines[i]); return b"\n".join(lines)
    if kind == "bad number":
        spans = [m.span() for m in NUMBER.finditer(data)]
        if not spans: return data + b"\nnan\n"
        a, b = rng.choice(spans)
        return data[:a] + rng.choice(BAD_NUMBERS) + data[b:]
    if kind == "long token":
        i = rng.randrange(len(lines)); lines[i] = lines[i] + b" " + b"x" * rng.choice((120, 5000, 70000)); return b"\n".join(lines)
    if kind == "flip bytes":
        buf = bytearray(data)
        for _ in range(5):
            if buf: buf[rng.randrange(len(buf))] = rng.randrange(256)
        return bytes(buf)
    if kind == "trailing lines":
        return data.rstrip(b"\n") if rng.random() < 0.5 else data + b"\n" * rng.choice((1, 3, 50))
    if kind == "empty":
        return b""
    if kind == "crlf":
        return data.replace(b"\n", b"\r\n")
    return data

# ---- what to load ---------------------------------------------------------------------------------------------------------------
LIST_DATA = ("import json, strangecalc as sc\n"
             "print(json.dumps([[iso, i.id, sc.data.load(iso, i.id).file] for iso in sc.data.ISOSPIN_CHANNELS for i in sc.data.catalogue(iso)]))")
LIST_MODELS = "import json, strangecalc as sc; print(json.dumps(sc.model.available_models()))"
LOAD_DATA = "import sys, strangecalc as sc; d = sc.data.load(int(sys.argv[1]), int(sys.argv[2])); print(len(d))"
LOAD_MODEL = "import sys, strangecalc as sc; sc.Model(sys.argv[1], int(sys.argv[2])); print('ok')"
ISO_DIR = {1: "1+4", 2: "2+6", 3: "3+5", 8: "8+10", 10: "8+10"}

def targets():
    """[(path of the file to mutate relative to the share directory, loader code, loader arguments)]"""
    out = []
    if opts.target == "data":
        r = child(LIST_DATA, [], SHARE, 300)
        if r.returncode != 0: sys.exit("cannot list the datasets: " + r.stderr[-300:])
        for iso, did, fname in json.loads(r.stdout.strip().splitlines()[-1]):
            cands = list((SHARE / "data").glob(f"*/iso.{iso}/{fname}")) or list((SHARE / "data").rglob(fname))
            if cands: out.append((str(cands[0].relative_to(SHARE)), LOAD_DATA, [str(iso), str(did)]))
    else:
        r = child(LIST_MODELS, [], SHARE, 300)
        if r.returncode != 0: sys.exit("cannot list the models: " + r.stderr[-300:])
        for name, isos in json.loads(r.stdout.strip().splitlines()[-1]).items():
            for iso in isos:
                sub = "1" if name == "VR-2014" and iso == 1 else ISO_DIR[iso]
                for f in sorted((SHARE / "models" / name / f"iso{sub}" / "init").rglob("*")):
                    if f.is_file(): out.append((str(f.relative_to(SHARE)), LOAD_MODEL, [name, str(iso)]))
    seen, uniq = set(), []
    for t in out:
        key = (t[0], t[1], tuple(t[2]))
        if key not in seen and opts.only in t[0]: seen.add(key); uniq.append(t)
    return uniq

def classify(p):
    err = p.stderr
    if re.search(r"AddressSanitizer|runtime error:|UndefinedBehaviorSanitizer", err): return "sanitizer report"
    if p.returncode < 0: return f"crash (signal {-p.returncode})"
    if "MemoryError" in err or "std::bad_alloc" in err: return "memory blow-up"
    if "Traceback" in err:
        last = [l for l in err.strip().splitlines() if l.strip()][-1]
        # the library's own refusals reach Python as RuntimeError/ValueError ("no data points read from ...")
        return "rejected cleanly" if re.match(r"(RuntimeError|ValueError|UnicodeDecodeError)\b", last) else "python exception"
    if p.returncode == 0: return "accepted"
    if p.returncode == 1:
        said = [l for l in err.splitlines() if l.strip() and not l.startswith(("INFO in", "WARNING in"))]
        # the library reports some errors on stdout; the capture in stdout_capture.h replays them to stderr, so a bare exit(1) is a finding
        return "rejected cleanly" if said else "silent exit"
    return f"other exit status {p.returncode}"

def site(err):
    m = re.search(r"#\d+ 0x[0-9a-f]+ in (\S+) (\S+/(?:strangecalc-wrapper|website|core)/\S+)", err)
    if m: return m.group(1) + " " + m.group(2).split("/")[-1]
    m = re.search(r"(\S+\.(?:cpp|cc|h)):(\d+):\d+: runtime error", err)
    return (m.group(1).split("/")[-1] + ":" + m.group(2)) if m else ""

def run_worker(args):
    worker, jobs = args
    root = Path(tempfile.gettempdir()) / f"fuzz-readers-{os.getpid()}-{worker}"
    root.mkdir(); subprocess.run(["cp", "-rs", str(SHARE) + "/.", str(root)], check=True)
    results = []
    for rel, code, largs, kind, seed in jobs:
        target, original = root / rel, SHARE / rel
        mutated = mutate(original.read_bytes(), random.Random(seed), kind)
        target.unlink(); target.write_bytes(mutated)
        try:
            p = child(code, largs, root, opts.timeout)
            res, err = classify(p), p.stderr
        except subprocess.TimeoutExpired as e:
            res = "hang"; err = e.stderr.decode(errors="replace") if isinstance(e.stderr, bytes) else (e.stderr or "")
        target.unlink(); os.symlink(original, target)
        if opts.keep and res not in ("accepted", "rejected cleanly"):
            d = Path(opts.keep); d.mkdir(parents=True, exist_ok=True)
            (d / f"{rel.replace('/', '__')}.{kind.replace(' ', '_')}.seed{seed}").write_bytes(mutated)
        results.append((rel, kind, seed, res, site(err), "" if res in ("accepted", "rejected cleanly") else err[-300:]))
    shutil.rmtree(root, ignore_errors=True)
    return results

if __name__ == "__main__":
    ts = targets()
    rng = random.Random(opts.seed)
    work = collections.defaultdict(list)
    n = 0
    for k, (rel, code, largs) in enumerate(ts):
        for m in range(opts.mutants):
            work[n % opts.jobs].append((rel, code, largs, KINDS[(m + k) % len(KINDS)], rng.randrange(1 << 30))); n += 1
    print(f"{len(ts)} files, {n} mutants, {opts.jobs} jobs, timeout {opts.timeout:g} s", flush=True)
    counts, findings = collections.Counter(), collections.defaultdict(list)
    with concurrent.futures.ThreadPoolExecutor(opts.jobs) as pool:
        for results in pool.map(run_worker, work.items()):
            for rel, kind, seed, res, where, err in results:
                counts[res] += 1
                if err or res not in ("accepted", "rejected cleanly"): findings[(res, where)].append((rel, kind, seed, err))
    print("\noutcomes:", dict(counts))
    by_kind = collections.Counter((res, kind) for (res, _), items in findings.items() for _, kind, _, _ in items)
    for (res, where), items in sorted(findings.items(), key=lambda kv: -len(kv[1])):
        rel, kind, seed, err = items[0]
        print(f"\n{res}  {('at ' + where) if where else ''}  ({len(items)} mutants), e.g. {rel}, mutation '{kind}', seed {seed}")
        if err.strip(): print("    " + err.strip().replace("\n", "\n    ")[-240:])
    if findings:
        print("\nfindings by mutation kind:", dict(collections.Counter(k for items in findings.values() for _, k, _, _ in items)))
    sys.exit(1 if findings else 0)
