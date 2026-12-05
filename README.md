# strangecalc

The Ghent **strangecalc** code: the **RPR-2007 / RPR-2011** Regge-plus-resonance models for kaon photo- and
electroproduction, p(γ,K⁺)Λ, p(γ,K⁺)Σ⁰ and p(γ,K⁰)Σ⁺ (L. De Cruz, P. Vancraeyveld, T. Corthals, S. Janssen,
J. Ryckebusch et al.), and the **VR-2014** Vrancx–Ryckebusch model for K⁺Λ and for pion production p(γ,π⁺)n and
n(γ,π⁻)p (T. Vrancx). The calculator used to run as a web service at Ghent University until the server was taken offline;
this repository brings it back as a maintained code base, a Python package and a web calculator that needs no server.

> **Status:** public since 2026-11-29, under GPL-2.0-or-later. The calculator is live at <https://wcosyn.github.io/strangecalc/>. The author
> list in `CITATION.cff` and the acknowledgements were confirmed by the authors (J. Ryckebusch for the Ghent authors on 2026-11-30, D. Ireland on 2026-12-02); the sources of
> the experimental data are in [`DATA_SOURCES.md`](DATA_SOURCES.md). See [ROADMAP.md](ROADMAP.md) for what is done and what is next.

## Use it

**Web calculator** ([try it](https://wcosyn.github.io/strangecalc/), source in [`web/`](web/README.md)): a static page that calculates in your browser (WebAssembly, no server) and plots
the result. To run it locally, build the module once (see [`wasm/README.md`](wasm/README.md)), then
`python3 -m http.server --directory web`.

**Python** (`pip install strangecalc` installs a binary wheel from [PyPI](https://pypi.org/project/strangecalc/) for Linux, macOS and
Windows; `pip install ".[plot]"` from a clone builds the ROOT-free core and needs GSL and a C++17 compiler):

```python
import numpy as np, strangecalc as sc
from strangecalc import plot

model = sc.Model("rpr-2011", iso=1)                        # p(g,K+)Lambda; also "rpr-2007", "VR-2014"
# the channel can also be named: sc.Model("rpr-2011", sc.Channel.GP_TO_KPLUS_LAMBDA) or channel="K+Lambda"
model.observable("diffcs", wlab=1.5, costhkcm=np.linspace(-1, 1, 21))   # micro-barn / sr, NaN if unphysical

data = sc.data.load(1, 134)                                # CLAS 2009; sc.data.catalogue(1) lists the datasets; a dataset can also be found by words of its description
ax = plot.curve(model, "diffcs", "costhkcm", np.linspace(-0.95, 0.95, 50), wlab=1.5)
print(data.chi2(model) / len(data))
```

The package bundles the models and the 155 experimental datasets (each linked to its paper). **Full guide:
[`python/README.md`](python/README.md)**: models and channels, every observable and its kinematics, electroproduction, the data readers,
`predict` and `chi2`, plotting, errors, threads. `notebooks/validation.ipynb` checks the models against the data and redraws about twenty-five model-versus-data figures of the Ghent papers
(RPR-2011, RPR-2007, VR-2014); CI executes it, and the rendered report is published with the calculator:
<https://wcosyn.github.io/strangecalc/validation/>.

**Command line and container**: `strangeCalculator type=photo iso=1 model=rpr-2011 obs=totcs energy-var=wlab,1.5,2.0,steps:3` prints a text
table (the program the old website called). Arguments, variable syntax, the 13 MB container image (`ghcr.io/wcosyn/strangecalc`) and examples:
[`docs/command-line.md`](docs/command-line.md).

**Compute API** ([`api/README.md`](api/README.md)): `docker build -f Dockerfile.api -t strangecalc-api .` then
`docker run -p 8000:8000 strangecalc-api`; `GET /models`, `POST /calculate` (JSON or CSV), with a strict schema, limits, rate limiting and
interactive docs at `/docs`. The web page can use it instead of the in-browser calculation (`?engine=api`).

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

**With ROOT and the fitting tools** (ROOT dictionary, `TDataset`/`TGridded`/`TAveragedObservable`, model I/O, the fit program; needs
ROOT 6.26+ with MathMore): this is not part of this repository but of **strangecalc-full**, which is this repository plus a `fitting/`
directory. Build it there without `-DSTRANGECALC_WITH_ROOT=OFF`. Here, ROOT-free is the only supported build.

Data and models are found in `<prefix>/share/strangecalc-wrapper`; set `STRANGECALC_DATA` to point the programs at
another directory with `data/` and `models/` (the tests use the copy in `strangecalc-wrapper/share`).

**Container:** a 13 MB `FROM scratch` image (static, ROOT-free) is published as `ghcr.io/wcosyn/strangecalc` (`:latest` follows `main`);
`docker build -t strangecalc .` builds the same image locally:

```bash
docker run --rm ghcr.io/wcosyn/strangecalc type=photo iso=1 model=rpr-2011 obs=totcs ang-diff=Omega elec-norm=0 \
    energy-var=wlab,1.5,2.0,steps:3
```

The ROOT variant of the container (about 4 GB) is built from strangecalc-full.

## How we know the results are right

The 2014 binary was run on 107 cases that cover every model, channel and observable the old site offered
(`reference/`). Every build and interface is held to those outputs and to each other:

- the command-line calculator and the library tests, with and without ROOT, static, on x86-64 and arm64, with fused
  multiply-add enabled and with unsigned `char` (two platform bugs that only showed up this way are fixed);
- the Python package replays all 107 cases, and the wheels run the same tests on Linux, macOS and Windows;
- the WebAssembly module replays them under Node, matches the native Python module on 210 further cases at 1e-12, and the
  web page is tested in a real browser against the API's results.

`strangecalc-wrapper/tests/expected/` holds output of the original 2014 library for the library tests.

Besides the numerical regression tests, a physics check compares the models with the data and redraws the figures of the Ghent
papers (RPR-2011, RPR-2007, VR-2014): the validation notebook, executed in CI and published as an HTML report at
<https://wcosyn.github.io/strangecalc/validation/> (source: `notebooks/validation.ipynb`). The data files themselves were
compared point by point with the HEPData records of their papers (`tools/check-hepdata.py`); the results are in
[`DATA_SOURCES.md`](DATA_SOURCES.md).

## Citing

If you use the calculator, please cite the paper(s) of the model you used:

- **RPR-2011:** Phys. Rev. C 86, 015212 (2012), [arXiv:1205.2195](https://arxiv.org/abs/1205.2195), and the earlier short
  version Phys. Rev. Lett. 108, 182002 (2012), [arXiv:1111.6511](https://arxiv.org/abs/1111.6511)
- **RPR-2007:** Phys. Rev. C 73, 045207 (2006), [arXiv:nucl-th/0510056](https://arxiv.org/abs/nucl-th/0510056), and
  Phys. Rev. C 75, 045204 (2007), [arXiv:nucl-th/0612085](https://arxiv.org/abs/nucl-th/0612085)
- **VR-2014:** Phys. Rev. C 89, 025203 (2014), [arXiv:1310.7715](https://arxiv.org/abs/1310.7715), and
  Phys. Rev. C 89, 065202 (2014), [arXiv:1404.4156](https://arxiv.org/abs/1404.4156)
- asymmetry and amplitude conventions: Phys. Rev. C 87, 055205 (2013), [arXiv:1303.2936](https://arxiv.org/abs/1303.2936)

The experimental data in `strangecalc-wrapper/share/data` are published measurements from many collaborations: please cite the
original papers too. [`DATA_SOURCES.md`](DATA_SOURCES.md) lists them, and `Dataset.reference` gives the paper of each dataset.
[`CITATION.cff`](CITATION.cff) is the software citation; its author list was confirmed by all the authors (2026-11-30 and 2026-12-02).
Releases are archived on Zenodo: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24761633.svg)](https://doi.org/10.5281/zenodo.24761633) is the DOI of
all versions (it always resolves to the latest release); version 11.1.0 is [10.5281/zenodo.24849698](https://doi.org/10.5281/zenodo.24849698) (11.0.1: [10.5281/zenodo.24763356](https://doi.org/10.5281/zenodo.24763356), 11.0.0: [10.5281/zenodo.24761634](https://doi.org/10.5281/zenodo.24761634)).

## Licence

strangecalc is free software under the **GNU General Public License, version 2 or (at your option) any later version**
(GPL-2.0-or-later); the full text is in [`LICENSE`](LICENSE) and every source file carries an
`SPDX-License-Identifier: GPL-2.0-or-later` line or the GPL header of the original authors. The licence was agreed with
the authors. It covers the code and the model parameter sets; the experimental data belong to the collaborations that
measured them (see `DATA_SOURCES.md`).

## About this port

This repository revives the 2014 strangecalc code base. The revival was carried out in 2026 by Wim Cosyn, who set the goals,
directed the work and supervised it throughout. The porting work itself (the CMake build, the tests against the original
results, the Python package, the compute API, the web calculator and the documentation) was done with Claude Sonnet 5.5, an AI
model from Anthropic used as a coding assistant (through Claude Code) under that supervision.

Wim Cosyn takes responsibility for this work, including any errors introduced during the port. Responsibility for the physics
models, their parameters and the experimental data remains with the original authors and the experimental collaborations; an
error that was introduced by the port is not theirs. The port is checked against the output of the original 2014 binary
(107 reference cases, see `reference/`) and against the original library's test output, but it has not been independently
reviewed. If you find a discrepancy, please open an issue.

## Acknowledgements

strangecalc was developed in the nuclear theory group at Ghent University (Department of Physics and Astronomy), with D. Ireland
(University of Glasgow) as a close collaborator on parts of the project (L. De Cruz, now at Vrije Universiteit Brussel, did all her work on the code
while at Ghent University). The authors of the code are T. Corthals, L. De Cruz, D. Ireland, S. Janssen, P. Vancraeyveld and T. Vrancx (`strangecalc-wrapper/AUTHORS`); the
models are described in the papers listed under *Citing*, with J. Ryckebusch. This port (CMake build, Python package, web
calculator, tests) builds on the original 2014 sources and is checked against the results of the original binary. The 2026 revival was
carried out by W. Cosyn at Florida International University and is supported by the U.S. National Science Foundation under grant
PHY-2239274. The experimental data are courtesy of the SAPHIR, CLAS, GRAAL, LEPS, CB-ELSA/TAPS, MAMI and other collaborations and
of the papers in `DATA_SOURCES.md`; we thank N. Hassall (University of Glasgow) for the CLAS photon beam asymmetries of the neutron channels,
S. Prakhov for the preliminary MAMI-C K⁰Σ⁺ data (published as Aguar-Bartolomé et al., Phys. Rev. C 88, 044601) and B. Carnahan, whose
Ph.D. thesis holds the CLAS '03 K⁰Σ⁺ data. Bibliographic data come from INSPIRE-HEP, and [HEPData](https://www.hepdata.net) provided the tables
the data files were compared with. [GSL](https://www.gnu.org/software/gsl/) provides the
special functions and integration, [ROOT](https://root.cern) the optional fitting layer.

## Layout

| Path | What it is |
|---|---|
| `strangecalc-wrapper/` | The physics library `libStrangecalc` (v11.0; v10.3 was the 2014 version), the CLI tool `strangeweb`, the model parameter sets (`share/models`), the experimental database (`share/data`) and the library tests |
| `website/strangecalc-site/` | The C++ command-line calculator `strangeCalculator` (the old PHP front-end was retired for security reasons and is not part of this repository) |
| `core/` | `CoreModel.h`: the framework-neutral calculator core shared by the Python and WebAssembly modules |
| `python/` | The Python package `strangecalc` (pybind11 module, data readers, matplotlib helpers, tests) |
| `api/` | The FastAPI compute service (an alternative to the in-browser calculation); see its README |
| `docs/` | Guides: the command-line program and the container image |
| `web/` | The web calculator: a static page that calculates in the browser, plus the tests of its logic |
| `wasm/` | The WebAssembly build (Emscripten) and its tests |
| `reference/` | Output of the **original 2014 binary** for 107 cases, with the scripts that produced it and the comparison tool |
| `notebooks/` | The validation notebook (models against data) |


### Where the sources came from

| Path | Source (svn URL @ revision) |
|---|---|
| `strangecalc-wrapper/` | `ssftrac.ugent.be/anonymous/svn/strangecalc/strangecalc-wrapper/trunk` @ r2721 (2014-10-07, last commit by tvrancx) |
| `website/strangecalc-site/` | `ssftrac.ugent.be/svn/tvrancx/research/strangecalc-site` @ r434 (2014-10-21) |

The svn working copies came from `/usr/src/{wrapper,viewer}-source-dir` and `/usr/src/strangecalc-site` on the
server disk image (`rprmodel.squashfs`). **Only the svn-versioned files were copied.** Build products, generated
ROOT dictionaries and autotools output were left out. All versioned files match their svn pristine copies,
except `website/strangecalc-site/compile`, which held an uncommitted local edit and was copied as found (it has since been replaced by CMake).
The svn *history* was not on the image: there was only a working copy, not the repository itself.

Deliberately left out (still on the image if needed):
- `/opt/strangecalc/rootdoc` (2.1 GB of generated ROOT/Doxygen HTML) and `/var/www/api` (generated docs)
- `/opt/intel` (Intel compiler 2013) and `/opt/software` (ROOT 5.34.14 and Intel compiler tarballs)
- `/usr/src/root` (the ROOT 5.34.14 source tree) and the installed binaries in `/usr/local/{StrangCalc,root}`

