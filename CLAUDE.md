# CLAUDE.md

Guidance for working in this repository. Read [README.md](README.md) for the overview and [ROADMAP.md](ROADMAP.md) for
what is done and planned (keep the roadmap current when you finish something).

## What this is

The Ghent **strangecalc** code (RPR-2007/2011 and VR-2014 models for kaon and pion photo- and electroproduction): a C++
physics library, a CLI, a Python package, a FastAPI service and a static web calculator that runs the model in the browser
(WebAssembly). The repository is **public** (since 2026-11-29; GPL-2.0-or-later, agreed with the authors). Do not publish packages (PyPI, conda-forge) or a release without the maintainer's confirmation (ROADMAP phase 5). Releasing (done for v11.0.0, v11.0.1 and v11.1.0): bump the version in `pyproject.toml`, `python/strangecalc/__init__.py`, `strangecalc-wrapper/CMakeLists.txt` (and SOVERSION) and `CITATION.cff` (`version`, `date-released`) in a PR; with the repository enabled in Zenodo, `gh release create vX.Y.Z` on the merged `main` is archived automatically (Zenodo reads `CITATION.cff`); the DOI in `CITATION.cff` is the concept DOI and stays. The tag also builds the wheels and, after the maintainer approves the `pypi` environment in that Actions run, publishes them to PyPI (`wheels.yml`, trusted publishing); a PyPI version can be neither changed nor reused, so check the metadata before tagging. The author list and the acknowledgements were confirmed by the authors (J. Ryckebusch for the Ghent authors on
2026-11-30, D. Ireland on 2026-12-02).

## Build and test (run these before opening a PR)

```bash
# ROOT-free (the calculator; this is what Python, wheels, WebAssembly and the container use)
cmake -S . -B build -DSTRANGECALC_WITH_ROOT=OFF && cmake --build build -j && ctest --test-dir build -j   # 123 tests
# the ROOT build (fitting, TDataset, ...) needs the strangecalc-full repository (it adds fitting/)
# Python: python/tests (pytest; replays the 107 reference cases); API: api/tests; web logic: web/tests (see web/README.md)
# WebAssembly: wasm/README.md (Docker image emscripten/emsdk:7.0.1 through wasm/emsdk.sh)
```

CI runs on pushes to `main` and on pull requests (`.github/workflows/`). From `main`, `pages.yml` deploys the web calculator and the executed validation notebook
(`/validation/`), and `container.yml` publishes the CLI image to `ghcr.io/wcosyn/strangecalc`; neither runs on pull requests, so check their runs after a merge. Look at the run before merging.

Every change must keep the ROOT-free build at 123 tests. CI (`.github/workflows/`) runs the ROOT-free builds plus
Python, wheels (Linux, macOS, Windows), API, web and WebAssembly jobs; if CI cannot run, say what was only verified locally.

## Ground truth

- `reference/` holds output of the **original 2014 binary** for 107 cases; `strangecalc-wrapper/tests/expected/` holds the
  original library's output. All interfaces (CLI, Python, API, WebAssembly) are pinned to them. A change that moves a
  reference result needs a reason; deviations from the 2014 library are recorded explicitly (see the tests' `expected-patches/`
  when present).
- Units: the library works in **MeV and MeV^2**; Python and the web page use GeV. `t` and `u` are the true Mandelstam values.
- `strangecalc-wrapper/share/models` and `share/data` are needed at run time (`STRANGECALC_DATA`). Initialising a model loads the
  experimental datasets it was fitted to; skipping that changes some results (about 0.2 % in channel 3), so do not "optimise" it away.

## Structure

`strangecalc-wrapper/` library, tests, models and data (its `STRANGECALC_NO_ROOT` parts are the ROOT-free stand-ins; the ROOT layer itself is in strangecalc-full) · `core/CoreModel.h` calculator core shared by Python and WebAssembly ·
`python/` package · `api/` service · `web/` page (`compute.js` is a port of the API's grid logic) · `wasm/` build and tests ·
`website/strangecalc-site/` the C++ CLI `strangeCalculator` (used by tests and the container) · `notebooks/` validation notebook. The old PHP
site is not part of this repository: never restore, build or deploy it (CI fails if a workflow or Dockerfile mentions a `legacy` directory).

This is the **public calculator repository**; it was split off the private development repository on 2026-11-29. The fitting machinery (fit driver, ROOT layer, `.root` data, viewer) lives in the separate `strangecalc-full` repository, a downstream copy of this one plus `fitting/` that follows it by merging `upstream/main` in a sync pull request. Shared code is changed only here (ROADMAP, "Working with two repositories").

## Gotchas

- The C++ library keeps **global state**, is not thread-safe, and calls **`exit(1)`** on many errors (`error_exit`). Callers validate
  inputs first; the web page runs each request in its own worker, the API in a worker process.
- Results do not depend on call order: `tools/order-dependence.py` checks the Python API (140 cases, six orderings, bit-identical) and the
  command-line engine (`run_cli`, 107 cases). The CLI engine used to keep state between runs in function-local statics (fixed); the
  suite still runs reference cases in a fresh interpreter, which is not needed any more but harmless. The CLI engine reports malformed
  arguments with `ERROR:` and exit status 1 (it used to abort).
- Electroproduction observables are virtual-photon cross sections (μb/sr) normalised with Hand's flux, K = (W² − M²)/2M; the flux Γ_v is
  not applied. **Only `diff_t+l` (dσ_U = dσ_T + ε dσ_L, not the plain sum) and the six recoil polarizations depend on ε**; σ_L, σ_T, σ_LT, σ_TT,
  σ_LT′ and σ_TT′ contain no ε. `elec_norm=1` (`ElectroNorm.WITH_SQRT2`) prints the LT interference cross sections (`diff_tl_unpol`, `diff_tl_epol`, and only those) √2 smaller than
  `elec_norm=0` (`NO_SQRT2`; it moves the √2 of the formula's prefactor). The page's lepton block is shown only for the ε-dependent observables (`NEEDS_LEPTON`); tests pin all of this.
- `iso` is the library's isospin-channel number (1 to 6 kaon production, 7 to 10 pion production, 11 and 12 kaon capture; the table is in
  `TKinematics::ChangeIsospinChannel`). The Python package names them in `strangecalc.Channel` (an `IntEnum`, so numbers keep working; `ElectroNorm`
  does the same for `elec_norm`). A new channel or convention goes into `python/strangecalc/enums.py` and `python/tests/test_names.py`.
- Electroproduction has **no `totcs` or `diffcs`**: the library exits ("Observable of type 'totcs' not implemented!"). The catalogue
  (`strangecalc.model.OBSERVABLES`, `web/models.json`) lists the 13 observables the old site offered; keep them in sync.
- Legacy code has had **latent undefined behaviour** (buffer overflows, unsigned `char`, floating-point exactness with FMA). When
  something differs only on one platform or compiler, suspect UB first. Prefer bounded `snprintf`/width-limited `scanf`.
- `fscanf`/`fgets` results are being checked (`checked_io.h` where merged); importers size loops by counting newlines, so a trailing
  blank line must not add a record.
- WebAssembly floating point is strict IEEE with musl's libm: expect about 1e-12 relative differences from native in observables
  with cancellations; the physics reference tolerance is 1e-3.
- The library prints some errors on **stdout** before `exit(1)`. While a model loads, stdout is captured (`strangecalc-wrapper/src/stdout_capture.h`, used by
  `TStrangeModel::SetStrangeModel` and the core) and replayed to stderr on `exit()`, never discarded, on every platform **including WebAssembly** (there the capture was once a no-op,
  so the command-line build printed the library's banner and prompts and failed the reference replay); the page's worker reads stderr
  and stdout and `libraryError` (`web/compute.js`) picks the message. A bare `exit(1)` without a message is a bug. The web module must be linked with `-sEXIT_RUNTIME=1` (`wasm/CMakeLists.txt`), or the `atexit` replay never runs; rebuild `wasm/work/build-web` from scratch after changing link flags (CMake caches `CMAKE_EXE_LINKER_FLAGS`).
- The file readers are fuzzed (`tools/fuzz-readers.py`, ideally with the sanitizer build): a truncated or damaged data or model file must give
  an `ERROR:` message, never a hang or a crash. Loops that read "until a terminator" need an end-of-file exit (`checked_io.h` guards the
  wrapped `fscanf`/`fgets` calls; C++ stream loops need their own), and every write into `datapoints[]` goes through `SC_DP()`.
- Do not commit build output (`wasm/work/`, `build*/`); check `git status` before the first commit of a new directory.

## Working agreements (from the maintainer)

- One pull request per major step; stack branches when steps depend on each other, and **check each PR's base branch** after
  creating or retargeting it. Do not merge a PR unless asked. Do not force-push without explicit permission.
- **`main` is protected** (since 2026-11-29): no direct pushes, no force-pushes, no deletion; every change is a pull request whose 13 `ci.yml` jobs must
  pass (Compute API, Docker image, Python 3.10/3.12/3.14, Sanitizers, WebAssembly, Web front-end, the five "Without ROOT" variants). The `wheels` workflow is
  not required but look at it when Python or library files change. Admin bypass exists for emergencies; do not use it (`gh pr merge --admin`) without asking.
  Renaming a CI job or matrix label breaks the required check until the protection is updated (`gh api -X PUT repos/wcosyn/strangecalc/branches/main/protection`).
  `gh pr edit --base` fails here (Projects classic); retarget with `gh api -X PATCH repos/wcosyn/strangecalc/pulls/N -f base=main`.
- Report plainly what was verified, what was only verified locally, and what was not run.
- Never expose or restore the old PHP site; any new web code must avoid building shell commands from user input.
