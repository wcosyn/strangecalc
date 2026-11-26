# GhentExclusive: strangecalc resurrection

This repo rescues the Ghent **strangecalc** code and its web calculator, which used to run at Ghent University
and was taken offline. The calculator served:

- **RPR-2007 / RPR-2011**, the Regge-plus-resonance models for kaon photo- and electroproduction:
  p(γ,K⁺)Λ, p(γ,K⁺)Σ⁰, p(γ,K⁰)Σ⁺ (L. De Cruz, P. Vancraeyveld, T. Corthals, S. Janssen, J. Ryckebusch et al.)
- **VR-2014**, the Vrancx–Ryckebusch model for K⁺Λ (iso 1) and pion production p(γ,π⁺)n and n(γ,π⁻)p
  (iso 8, 10) (T. Vrancx)

The code is shared **privately for now**. It carries GPL-2.0-or-later headers, but publishing should wait
until the authors have been contacted and acknowledged. See [ROADMAP.md](ROADMAP.md).

## Build and test

Two ways to build, from the same sources:

**Without ROOT** (calculator only; needs GSL, CMake 3.20+ and a C++17 compiler):

```bash
cmake -S . -B build -DSTRANGECALC_WITH_ROOT=OFF -DCMAKE_INSTALL_PREFIX=$HOME/strangecalc
cmake --build build -j
ctest --test-dir build -j        # 107 regression cases + 16 library tests
cmake --install build
$HOME/strangecalc/bin/strangeCalculator type=photo iso=1 model=rpr-2011 obs=totcs ang-diff=Omega \
    elec-norm=0 energy-var=wlab,1.5,2.0,steps:3
```

Add `-DSTRANGECALC_STATIC=ON` for fully static executables (about 4 MB each, needs `libgsl.a`).

**With ROOT** (default; adds the ROOT dictionary, `TDataset`/`TGridded`/`TAveragedObservable`, model I/O, fitting
and plotting; needs ROOT 6.26+ with MathMore): same commands without `-DSTRANGECALC_WITH_ROOT=OFF`.
CI builds with ROOT 6.32 and 6.38; it also builds locally with ROOT 6.40 and GCC 15.

Data and models are found in `<prefix>/share/strangecalc-wrapper`; set `STRANGECALC_DATA` to point the programs at
another directory with `data/` and `models/` (the tests use the copy in `strangecalc-wrapper/share`).
`reference/` holds output of the original 2014 binary and `strangecalc-wrapper/tests/expected/` output of the
original library; the tests compare against both, in every configuration.

**Container:** `docker build -t strangecalc .` makes a 13 MB `FROM scratch` image (static, ROOT-free):

```bash
docker run --rm strangecalc type=photo iso=1 model=rpr-2011 obs=totcs ang-diff=Omega elec-norm=0 \
    energy-var=wlab,1.5,2.0,steps:3
```

`Dockerfile.root` builds the ROOT variant (about 4 GB).

## Python

```bash
pip install ".[plot]"        # builds the ROOT-free core; needs GSL (libgsl-dev) and a C++17 compiler
```

```python
import numpy as np, strangecalc as sc
from strangecalc import plot

model = sc.Model("rpr-2011", iso=1)                        # p(g,K+)Lambda
model.observable("diffcs", wlab=1.5, costhkcm=np.linspace(-1, 1, 21))   # micro-barn / sr, NaN if unphysical

data = sc.data.load(1, 134)                                # CLAS 2009; sc.data.catalogue(1) lists the datasets
ax = plot.curve(model, "diffcs", "costhkcm", np.linspace(-0.95, 0.95, 50), wlab=1.5)
print(data.chi2(model) / len(data))
```

The package bundles the models and the text datasets. `python/tests` replays all 107 reference cases through it.
`notebooks/validation.ipynb` compares the models with data (CI executes it and uploads the HTML).
The Python layer checks arguments itself because the C++ code answers errors with `exit(1)`.

## Layout

| Path | What it is | Source (svn URL @ revision) |
|---|---|---|
| `strangecalc-wrapper/` | The physics library `libStrangecalc` (v10.3), the CLI tools `strangecalc` and `strangeweb`, model parameter sets (`share/models`), the experimental database (`share/data`) and the test suite | `ssftrac.ugent.be/anonymous/svn/strangecalc/strangecalc-wrapper/trunk` @ r2721 (2014-10-07, last commit by tvrancx) |
| `strangecalc-viewer/` | A ROOT GUI viewer, `strangeViewer` (not used by the website) | `.../strangecalc/strangecalc-viewer/trunk` @ r2721 |
| `website/strangecalc-site/` | The small C++ CLI `strangeCalculator` that the old PHP called (its HTML/JS/PHP front-end is in `legacy/old-site/`, **do not expose**) | `ssftrac.ugent.be/svn/tvrancx/research/strangecalc-site` @ r434 (2014-10-21) |
| `legacy/legacy-deploy/` | A snapshot of what was actually deployed on the server: `/var/www/calc`, the Apache vhost, the doc-generation scripts from `/opt/strangecalc`, and `strangecalc-config` / `strangecalc-env.sh` | Disk image of the server (Debian 7) |

The svn working copies came from `/usr/src/{wrapper,viewer}-source-dir` and `/usr/src/strangecalc-site` on the
server disk image (`rprmodel.squashfs`). **Only the svn-versioned files were copied.** Build products, generated
ROOT dictionaries and autotools output were left out. All versioned files match their svn pristine copies,
except `website/strangecalc-site/compile`, which held an uncommitted local edit and was copied as found (it has since been replaced by CMake).
The svn *history* was not on the image: there was only a working copy, not the repository itself.

Deliberately left out (still on the image if needed):
- `/opt/strangecalc/rootdoc` (2.1 GB of generated ROOT/Doxygen HTML) and `/var/www/api` (generated docs)
- `/opt/intel` (Intel compiler 2013) and `/opt/software` (ROOT 5.34.14 and Intel compiler tarballs)
- `/usr/src/root` (the ROOT 5.34.14 source tree) and the installed binaries in `/usr/local/{StrangCalc,root}`

## How the old site worked

```
browser ─POST─> submit.php ─shell_exec─> /usr/local/StrangCalc/bin/strangeCalculator type=… iso=… model=… obs=… energy-var=…
                                              │  (website/strangecalc-site/*.cpp, linked against libStrangecalc + ROOT 5)
                                              └─> TStrangeModel::GetCalcpoint() per kinematic point → text table → <pre> in the page
```

Original build (from `config.log`):

```bash
./configure --prefix=/usr/local/StrangCalc --with-rootsys=/usr/local/root         # wrapper
./configure --prefix=/usr/local/StrangCalc --with-strangecalc=/usr/local/StrangCalc \
            --without-strangecalc-deuteron --with-rootsys=/usr/local/root          # viewer
website/strangecalc-site/compile                                                   # strangeCalculator
```

Dependencies were ROOT 5.34 (with MathMore), GSL, autotools/libtool and rsync, built with g++ or icc.
The results are computed live; they are not read from precomputed grids.
