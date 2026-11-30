# SPDX-License-Identifier: GPL-2.0-or-later
"""Truncated or emptied data files must give a clean error: never a hang, a crash or a runaway read.

Found by tools/fuzz-readers.py. Many importers read "until the terminator" or "until the keyword"; on a file that lacks it the read
failed at end of file forever, so the loop either never ended or kept appending data points until it overran the data array. A bad
file is now refused with "ERROR: unexpected end of file ..." (checked_io.h) or by the library's own checks, and every write into the
data array is bounds-checked.
"""
import os
import shutil
import subprocess
import sys

import pytest

import strangecalc as sc

SHARE = sc.model._share_dir()
LOAD = "import sys, strangecalc as sc; print(len(sc.data.load(int(sys.argv[1]), int(sys.argv[2]))))"

# files whose importers hung or crashed on a damaged file, one or more per importer family
FILES = ["diff.saphir.03", "rec.clas.poscos.09", "diff.clas.2010", "diff.cbelsa-taps.07", "diff.clas.exfwang.HE.10",
         "pho.leps.06", "lambda-3str-2.567.dat", "tar.graal.poscos.08", "rec.desy.t.72", "pho.slac.t.79", "diff.clas-cmu.03",
         "carman_2009_PRC79-065205_lt_ratio.dat", "jlab_e93_018"]


@pytest.fixture(scope="module")
def catalogue():
    """{file name: (iso, dataset id)} for the files above."""
    found = {}
    for iso in sc.data.ISOSPIN_CHANNELS:
        for info in sc.data.catalogue(iso):
            f = sc.data.load(iso, info.id).file
            if f in FILES and f not in found:
                found[f] = (iso, info.id)
    return found


def _link_or_copy(src, dst):
    """Cheapest way to make ``dst`` look like ``src``: a symbolic link, else a hard link (Windows without the symlink privilege), else a copy.
    The caller replaces files by unlinking them first, so the original is never written through a link."""
    for make in (os.symlink, os.link):
        try:
            make(src, dst)
            return
        except (OSError, NotImplementedError):
            pass
    shutil.copy2(src, dst)


def copy_share(tmp_path):
    """A copy of the share directory (links where possible) in tmp_path."""
    shutil.copytree(SHARE, tmp_path, copy_function=_link_or_copy, dirs_exist_ok=True)


def damaged_share(tmp_path, iso, name, how):
    """A copy of the share directory (links where possible) in which one data file is replaced by a damaged version."""
    copy_share(tmp_path)
    matches = list((tmp_path / "data").glob(f"*/iso.{iso}/{name}")) or list((tmp_path / "data").rglob(name))
    target = matches[0]
    original = target.resolve().read_bytes()
    target.unlink()
    target.write_bytes(b"" if how == "empty" else original[: len(original) // 2])
    return tmp_path


@pytest.mark.parametrize("how", ["empty", "truncated"])
@pytest.mark.parametrize("name", FILES)
def test_a_damaged_data_file_is_refused_cleanly(name, how, tmp_path, catalogue):
    if name not in catalogue:
        pytest.skip(f"{name} is not in the catalogue")
    iso, did = catalogue[name]
    share = damaged_share(tmp_path, iso, name, how)
    try:
        r = subprocess.run([sys.executable, "-c", LOAD, str(iso), str(did)], capture_output=True, text=True, timeout=60,
                           env={**os.environ, "STRANGECALC_DATA": str(share)})
    except subprocess.TimeoutExpired:
        pytest.fail(f"{name} ({how}): the importer hangs")
    assert r.returncode >= 0, f"{name} ({how}): crashed with signal {-r.returncode}"
    if r.returncode != 0:          # refused: the library's own error, exit(1) or a Python error raised by the module
        assert r.returncode == 1, (name, how, r.returncode, r.stderr[-300:])
        assert any(k in r.stderr for k in ("ERROR", "Error", "RuntimeError", "ValueError")), r.stderr[-300:]



def test_an_error_the_library_prints_on_stdout_is_not_lost(tmp_path):
    """The library reports some errors on stdout and then calls exit(1); while the model loads, stdout is silenced.
    The silenced text must be replayed to stderr on exit, not discarded (it used to be a process that dies without a word)."""
    copy_share(tmp_path)
    target = tmp_path / "models/rpr-2011/iso1+4/init/numinput/formfactors.proton"
    original = target.resolve().read_text()
    target.unlink()
    target.write_text("".join(original.splitlines(True)[:3]) + "X\n")
    r = subprocess.run([sys.executable, "-c", "import strangecalc as sc; sc.Model('rpr-2011', 1, reaction='electro')"],
                       capture_output=True, text=True, timeout=60, env={**os.environ, "STRANGECALC_DATA": str(tmp_path)})
    assert r.returncode == 1
    assert "No info about EM form factor" in r.stderr, r.stderr[-300:]


def test_loading_a_model_prints_nothing_on_stdout():
    r = subprocess.run([sys.executable, "-c", "import strangecalc as sc; sc.Model('rpr-2011', 1)"], capture_output=True, text=True,
                       timeout=120)
    assert r.returncode == 0 and r.stdout == "" and "Storing" not in r.stderr, (r.stdout[-200:], r.stderr[-200:])
