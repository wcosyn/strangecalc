# Roadmap: bringing strangecalc back online

Goal: a maintained, buildable code base, a Python interface with modern plotting, and a public web calculator for
the RPR and VR models that is cheap and safe to host. Ideally it runs from GitHub with as little server
administration as possible.

This roadmap documents the 2026 revival of the code, carried out by Wim Cosyn, who supervised Claude Sonnet 5.5 (an AI coding
assistant from Anthropic) doing the porting work and takes responsibility for it, including any errors introduced during the port.
Results are pinned to the output of the original 2014 binary (`reference/`).

Legend: `[x]` done and verified, `[ ]` to do. Last updated 2026-11-30.

## Where we are

| Phase | State |
|---|---|
| 0. Reference results from the original binaries | **done** |
| 1. Modern build, tests, CI, container | **done**; the image is published on `ghcr.io` |
| 2. Python interface, matplotlib plotting, validation notebook | **done**: module, data readers, plotting, wheels (Linux, macOS, Windows) and the notebook with the figures of the Ghent papers (parts A to D, the agreed set), published on Pages |
| 3. Safe web calculator | **done**: API and static front-end; the page is live on GitHub Pages (the API itself has no host, and the page does not need one) |
| 4. WebAssembly, no backend (optional) | **done**: the page calculates in the browser |
| 5. Opening it up (license, DOI, packages) | **in progress**: licence agreed, repository public, Pages live, wheels verified on all platforms; author list and acknowledgements confirmed by the authors; the DOI is minted (Zenodo) and the package is on PyPI (11.1.0); conda-forge is open |

Code state: phases 0 and 1 and the first part of phase 2 are on `main` (merged from the stacked branches
`phase1-modern-build` → `spike-no-root` → `rootless-core` → `python-interface` in pull request #1). All 11 CI jobs
were green (ROOT 6.32/6.38; ROOT-free dynamic, static, FMA, unsigned char, arm64; Docker; Python 3.10/3.12/3.14).
The repository is public (since 2026-11-29) and CI runs on every push to `main` and every pull request (19 jobs, all green on 2026-11-29).

## Starting point (2014 state, for reference)

- **Code:** `libStrangecalc` v10.3 has about 44k lines of C++ (`strangecalc-wrapper/src`). It is reasonably
  clean for its age: no `auto_ptr`, no CINT internals, no dynamic `throw()` specs. It used ROOT 5.34 classes
  and I/O (7 classes with `ClassDef` plus `rootcint` dictionaries), `TTree`/`TGraph` for the experimental
  datasets, MathMore integrators, and GSL directly for special functions, linear algebra and integration.
- **Build:** autotools and libtool with custom ROOT/GSL m4 macros, g++ and icc.
- **Plotting:** ROOT only: `TStrangeModel::MakeGraph` returns a `TGraph`, and the `strangeViewer` GUI
  (`strangecalc-viewer`) draws with `TCanvas`/`TMultiGraph`. The website printed text tables, no plots.
- **Web:** static HTML/JS (MathJax labels) → `submit.php` → `shell_exec` of a small C++ CLI (`strangeCalculator`)
  → a plain-text table. Every calculation ran live.
- **Security:** `submit.php` puts raw `$_POST` values into a shell command, which is remote command execution.
  Together with an unpatched Debian 7, Apache 2.2 and PHP 5 stack, this is almost certainly why the server was
  shut down. **None of the old PHP should be exposed again.**
- **Data:** everything the code needs is in the repo (about 8 MB): model parameter sets in `share/models`, and the
  experimental database in `share/data` (about 224 plain-text files, each with the source paper's arXiv id,
  observable and column names in its header, plus ROOT-format aggregates built from them). Git LFS isn't needed.
- **History:** only an svn working copy at r2721 survived, not the repository.

## Phase 0: Reference results from the original binaries — done

See [reference/](reference/README.md).

- [x] Run the original `strangeCalculator` from the disk image (unprivileged, via `bwrap`; no chroot or Docker needed)
- [x] Script a matrix covering every model × channel × observable the site offered (RPR-2011 iso 1, RPR-2007
      iso 1/2/3, VR-2014 iso 1/8/10, photo and electro, pure-background variants, kinematic-variable options)
- [x] Commit the outputs (107 runs, ~1 MB) with the generating script, manifest and checksums
- [x] Check the outputs are deterministic (bit-identical on re-run)

## Phase 1: Build it on a modern stack — done

- [x] **ROOT 6 and modern C++:** `rootcling` dictionary, current GCC; builds with ROOT 6.32 and 6.38 in CI and
      ROOT 6.40 + GCC 15 locally
- [x] **CMake replaces autotools** (old files removed, still in git history); no icc flags, no `svnversion`/`rsync`
      steps; data location overridable at run time with `STRANGECALC_DATA`
- [x] **ROOT-free build:** `-DSTRANGECALC_WITH_ROOT=OFF` needs only GSL and the C++ standard library. The
      calculator turned out to need ROOT only for strings, a tokenizer and (unused) file serialization;
      `strangecalc-wrapper/compat/` holds the small stand-ins and the sources carry ~35 lines of guards
- [x] **Fully static executables:** `-DSTRANGECALC_STATIC=ON` (~4 MB each)
- [x] **Tests in CTest:** 124 tests at the time (since the split the public repository's ROOT-free build has 123: the `strangecalc_chisquared` test moved to `fitting/` in `strangecalc-full`): the 107 reference cases compared against the original 2014 binary, and 17
      library tests (ported from the old shell scripts) compared against the original library. All pass with
      ROOT, without ROOT, static, and through the container
- [x] **GitHub Actions:** ROOT 6.32 and 6.38, ROOT-free dynamic, static, FMA (x86-64-v3) and arm64, and the Docker image
- [x] **Container:** 13 MB `FROM scratch` static image (`Dockerfile`); the ROOT variant is `Dockerfile.root` (~4 GB)
- [x] Found and fixed along the way: stale `tests/*_ok` files (regenerated from the original library),
      `pionHighE_test` that never compiled (left out), an uninitialized return value in the kaon-capture code
- [x] **Fixed a second portability bug that the arm64 job exposed.** On ARM Linux plain `char` is unsigned, so
      `line_count()` in `fitting.cpp` (`char c; while ((c = getc(f)) != EOF)`) never ended: the library tests that
      read experimental data hung. It was found by reproducing the hang on x86 with `-funsigned-char` and
      interrupting the process under gdb. A permanent `unsigned char` CI job keeps it fixed, and every ctest run now has a 300 s timeout.
- [x] **Fixed a latent floating-point bug that CI exposed.** The ROOT-free CI jobs failed on 10 `rpr-2007` iso-3
      photoproduction cases (up to a factor two at high energy) while everything passed locally. Cause: the
      compiler on the GitHub runners generated fused multiply-add code (`vmovsd`/FMA), which changes rounding;
      `FormFactor::value` detected the real-photon point with `Q2 != 0.0`, but the photon virtuality `-k·k` of a real
      photon is only exactly zero when rounding cancels. With FMA it is ~2e-11 MeV², so a vanishing coupling
      (a neutral particle) switched to the bare form factor shape (~1). The 2014 binary worked by luck of
      rounding. Fix: numerical noise on Q² below 1e-3 MeV² now counts as the real-photon point. Verified by
      bisecting object files and functions, and by building with `-march=x86-64-v3`, with `-ffp-contract=off`, with
      x87 extended precision and at `-O0` (all agree with the reference once fixed)
- [x] CI guards against this class of bug: ROOT-free builds with `-march=x86-64-v3` (FMA) and on arm64 (which
      fuses multiply-adds by default), next to dynamic and static
- [x] **Two more bugs found by the wheel builds.** (1) `fitting.cpp` read the 3-character nicknames of the `varinfo` file
      (`N11`) into `char tmpnickname[3]`, a one-byte overflow that happened to be harmless on Linux but made the first model
      load fail on macOS ("No matching coupl.iso.# and varinfo files"). (2) The CLI target `strangecalc` and the library
      target `Strangecalc` differed only by case, which Visual Studio reads as a project depending on itself (renamed to
      `strangecalc_cli`, same program name). Windows also needed the variable-length arrays and the stdout redirect made
      portable. A sanitizer CI job would likely find more of this kind (a local ASan run of the whole test suite was too
      slow to finish)
- [x] **A sanitizer pass found a third buffer overflow.** The Python test suite (all model channels, the importers of all 155
      datasets, the 107 reference cases) under AddressSanitizer and UBSan, and the 107 reference cases under valgrind: one
      real bug, a stack buffer overflow in the Regge-phase reader of the VR-2014 setup (`char phases[3]` for strings like
      `0,1`), fixed; nothing else in the paths the tests exercise (0 valgrind errors, 0 ASan/UBSan reports). The recipe is
      `tools/run-sanitizers.sh` and a `sanitizers` CI job. Not covered: code no test runs (kaon capture, the ROOT layer)
- [x] **Bounded the fixed-size string buffers** (about 700 `strcpy`/`strcat` calls and 198 `scanf` reads). Three layers, each
      measured rather than assumed: (1) every `%s` of a checked read now has a width derived from its destination array (the
      100-byte `dump` buffer overflowed on any 100-character token; ten shipped data files contain a 142-dash line that the
      importers happen never to read into it), and all 155 datasets load byte-identically before and after; (2) the folders that
      enter from outside (`STRANGECALC_DATA`, a model file, a stored ROOT model) are limited to 2048 characters with a clear
      error (`bounded_path.h`), which makes the 63 `strcpy(filename, folder); strcat(...)` chains provably fit (worst case 525
      appended bytes); (3) the kinematics format string, which went into a 100-byte heap buffer unchecked, is checked. The other
      copies are literals into fields that fit (all 67 `observable[15]` and 28 `nickname[4]` literals checked). Tests: a unit test
      of the limits (`wrapper/BoundedPath`) and a Python test for the format string. Not converted: the `strcpy`/`strcat` chains
      themselves (safe by the folder limit, noted in `bounded_path.h`)
- [x] **Order dependence checked, and two command-line engine bugs fixed.** `tools/order-dependence.py` compares every result with a
      fresh-process value after repeating, reversing and shuffling the same cases in one process: the **Python API and the
      library are order-independent** (140 cases, six orderings, bit-identical), so the web calculator, the API and WebAssembly
      are unaffected. The **command-line engine was not**: its `kinematics()` and `calcInfo()` function-local statics survived from
      one `StrangeCalculator` to the next, so in one process 56 to 61 of the 107 reference tables came out truncated or wrong
      (a standalone CLI run was always fresh, which hid it); each calculator now starts from the initial state. And missing or
      malformed arguments (`""`, `type=photo`, `energy-var=wlab`, a range without steps, ...) made it index past the end of a
      vector and abort; they now give `ERROR: ...` and exit status 1. Tests: an in-process regression test and 9 malformed
      argument cases (both verified to fail without the fix)
- [x] **Fuzzing the file readers found a hang/crash class and four more memory bugs** (`tools/fuzz-readers.py`: damages one data or
      model file per mutant, loads it in a child with a timeout, optionally under the sanitizers). The dataset importers read "until
      the terminator" or "until the keyword"; on a truncated file the read fails at end of file forever, so the loop never ended or
      appended points until it overran the data array: 53 hangs and 32 segfaults in 775 mutants. Fixed with an end-of-file loop guard in
      `checked_io.h` (1000 failed reads in a row stop the program with an error), a bounds check on every write into the data array
      (1003 sites) and initialised buffers; the form-factor reader (a C++ stream loop) got its own guard. The model-file readers had
      55 sanitizer reports in 525 mutants (an unvalidated class label used as an array index in three places, particle count checked
      after the write, an isospin-channel count, a `char[5]` copy, the form-factor table index and parameter count); all fixed. Final
      sanitizer runs: 775 dataset mutants and 525 model mutants without a hang, crash or sanitizer report. The 3 model-file mutants that
      exited silently are fixed: stdout is captured while a model loads (`stdout_capture.h`) and replayed to stderr on `exit()`; the web worker
      also reads stdout (`libraryError` in `compute.js`); the fuzzer counts a bare `exit(1)` as a finding (945 model mutants: none)
- [x] Merge the branches to `main` (pull request #1)
- [x] Publish the image to `ghcr.io` from CI (2026-11-30): `.github/workflows/container.yml` pushes `ghcr.io/wcosyn/strangecalc` (public, amd64) on every
      push to `main` that touches the image's inputs (`:latest`, `:main`, `:sha-*`) and on `v*` tags (`:X.Y.Z`, `:X.Y`), then runs the pushed image.
      The tests run inside the image build. Only in this repository (`strangecalc-full` inherits the file but skips the job)
- [x] The 339 unchecked `fscanf`/`fgets` results now go through `checked_io.h` (`SC_FSCANF`, `SC_FGETS`): the return value is
      compared with the number of conversions in the format, known at compile time, and a short read is reported when
      `STRANGECALC_IO_REPORT` is set (behaviour unchanged otherwise). **Measuring with it on the shipped data found two data bugs**:
      the importers size their loop by counting newline characters, so a trailing blank line made `diff.leps.06`,
      `jlab_e93_018` and the `cxz_clas` sets store their last record a second time (73 -> 72, 10 -> 8, 190 -> 188 and 98 -> 96
      points). Fixed (the loop stops at the end of the file); only fit data (chi-squared, plots) was affected, no calculated
      observable. The expected output of `wrapper/test_iso2+3` moves by 0.24 % in the printed chi-squared, recorded as a patch
      in `strangecalc-wrapper/tests/expected-patches/`. The last four warnings (an unchecked `freopen` and three `sprintf` calls that could overflow a 4096-byte path buffer; now
      `snprintf` with a clear error) are fixed too: the ROOT-free and the ROOT builds compile without any warning
- ~~Doxygen API docs from the existing `doc/Doxyfile.in`~~ not planned (maintainer's decision, 2026-11-30; the Python and HTTP API guides cover the users)

## Phase 2: Python interface, matplotlib plotting, validation notebook

Plotting today is ROOT-only (see above), which ties every user to a ROOT installation. The plan is to put a Python
layer on the ROOT-free core and do all plotting with matplotlib (Plotly in the browser for the website).

### Python bindings

- [x] pybind11 module over the ROOT-free core, built with scikit-build-core (`pyproject.toml`, `python/`), so `pip install .` works; a 1.3 MB wheel installs and passes the tests in a clean virtualenv
- [x] A small, numpy-first API (`strangecalc.Model(name, iso, ...).observable(name, wlab=..., costhkcm=...)`; arrays broadcast, GeV units, `NaN` outside the physical region). The sketch below was the plan; the implemented call is `model.observable(...)` and `model.table(...)`:
      ```python
      import strangecalc as sc
      model = sc.Model("rpr-2011")                       # also "rpr-2007", "vr-2014"
      df = model.compute(iso=1, observables=["totcs", "diffcs"], wlab=1.5, costh=np.linspace(-1, 1, 41))
      ```
      with units, kinematic-variable choices (`W`, `s`, `E_cm`, `E_lab`; `cosθ`, `t`, `u`) and the channel,
      pure-background and normalization options of the old calculator, returning arrays or pandas DataFrames
- [x] Validate inputs (models, channels, observables, kinematic variables) in Python and raise `ValueError` instead of reaching `exit(1)`
      (the C++ code calls `error_exit`, which would kill the interpreter, so every call is checked first; the same whitelist can serve the web API)
- [x] Thread-safety: the library has global and static state, so the GIL is never released and calls are serialised; `multiprocessing` is the supported way to parallelise (documented in `python/README.md`)
- [x] Bundle `share/` in the wheel (models and the text datasets, not the ROOT files); `STRANGECALC_DATA` defaults to the packaged copy
- [x] pytest suite (`python/tests`, 133 tests) that replays `reference/manifest.tsv` through the Python API and compares with the same
      tolerances as the CTest cases, so Python, CLI and the original binary are all pinned to one another
- [x] Wheels with `cibuildwheel` for Linux (x86-64, arm64), macOS (Intel and Apple silicon, both verified in CI on 2026-11-29; the Apple-silicon wheel targets macOS 15 because it links the runner's Homebrew GSL) and Windows (x86-64, MSVC, GSL from vcpkg, DLLs bundled by delvewheel), CPython 3.10 to 3.14, the pytest suite run against each wheel (`.github/workflows/wheels.yml`). Linux builds use manylinux_2_28 (GSL 2.x). macOS wheels need macOS 14 or newer (the Homebrew GSL bottle's target). Publish later (phase 5)

### Experimental data in Python

- [x] Reader for the experimental datasets (`strangecalc.data`: `catalogue(iso)`, `load(iso, id)`, `Dataset.to_frame()`). It calls the library's own C importers, the same ones `TDataset` used, so the numbers are exactly what the fits saw, and no ROOT or `uproot` is needed. All 8 channels with data load (the original menu's dataset 129 of channels 1 and 2 selects no file and is skipped)
- [x] Attach the paper reference to the `Dataset`. First a best-effort scrape of the data files (101 of 155 hits, some wrong); now a
      curated table: `share/data/references.csv` (dataset -> paper, with `basis` = file / inferred / proposed / unknown) and
      `sources.csv` (52 papers with authors, title, journal, DOI, arXiv id, INSPIRE record, fetched from INSPIRE-HEP by
      `tools/fetch-sources.py`, so arXiv listings carry the published reference). `DATA_SOURCES.md` is generated from them. 100
      datasets name their paper in the file, 55 were identified from the description, **none awaits the authors any
      more**. The CLAS beam asymmetries of channels 4 and 5 (`pho.clas.09`, 'unpublished, communicated by N. Hassall') are in N. Hassall's
      Glasgow Ph.D. thesis (2010), as plots only; the plots equal the files except for **7 of the 36 K0 Sigma0 points** (1.3 GeV, cos=-0.25 with
      the opposite sign, and the whole 1.9 GeV bin; recorded as a possible error in the file, not corrected). Settled on 2026-11-30: the K0 Sigma+ sets, CLAS '03 = B. Carnahan's Ph.D. thesis (named in the file; all 48 values equal its
      Table A.1) and MAMI-C '12 = the preliminary version of Aguar-Bartolome et al., PRC 88, 044601 (main set equal to HEPData, plus a
      second, shifted set of energy bins that the paper says must not be used in fits because it is correlated with the main set; not
      used by the shipped models, which load only the CLAS '03 set in channel 3); `diff.spring8.04` (channels 1 and 2) is Sumihama et al., PRC 73, 035214,
      the K+ Sigma0 `diff.leps.06`/`pho.leps.06` are Kohri et al., PRL 97, 082003, as the files say (that paper also measured
      gamma p -> K+ Sigma0), and the Cornell 1974 pi+ n files are Bebek et al., PRD 9, 1229 (the files' "PRD 9, 5" is volume 9, issue 5;
      kinematics as in its abstract; no HEPData record, so the numbers are not compared)
- [x] Cross-check the data files against HEPData (2026-11-30): 25 of the 52 papers have a HEPData record (`hepdata` column of
      `sources.csv`); their 81 datasets were compared point by point (`tools/check-hepdata.py`, every unmatched line checked by hand) and
      the result is the `hepdata` column of `references.csv` (and `hepdata_tables`: which tables of the record hold the dataset), shown in
      `DATA_SOURCES.md` and `Dataset.reference`: 72 equal, 6 equal where
      both have the point (including the two MAMI-C '12 sets), 1 equal after a unit conversion (CLAS '10 K+ Sigma-: dsigma/dOmega against HEPData's dsigma/dcos), 1 read from a
      graph (DESY '72 recoil polarization: agrees within reading accuracy; opposite sign to HEPData, the file has the model's sign, so it is a
      convention difference, not an error) and **1 with a wrong point** (Cornell '77 K+ Lambda, iso 1
      dataset 502: one point carries the value of another kinematic setting; not corrected yet, it would change the fit data). HEPData
      itself has a few errors on the way (a mislabelled energy in Sumihama Table 14, swapped table descriptions for Kohri, two error typos
      and seven missing values for Bebek '78)
- [ ] Open data questions, kept as notes in `references.csv` (shown in `DATA_SOURCES.md`; the data files are not changed until the
      data's authors confirm): the Cornell '77 K+ Lambda point (iso 1, dataset 502), and the CLAS beam asymmetry of gamma n -> K0 Sigma0
      (iso 5, dataset 101: the E=1.9 GeV bin and one point at 1.3 GeV differ from the plots of the thesis it comes from)
- [x] Data file legends: ten files (`diff.clas.03`, both `mami-c.2012`, `pho.clas.09` of channels 4 and 5, `diff.clas.2010`,
      `diff.cbelsa-taps.07`, the `dummy.*` copies) labelled column 3 "W (GeV)"; it is the photon lab energy, as the importers read it
      (2026-11-30, comment lines only)
- [x] Names for the numeric codes (2026-12-04): `strangecalc.Channel` (an `IntEnum` of the library's 12 isospin channels, with `.label`, `.reaction`, `.target` and
      `Channel.parse` for names and labels as text) wherever `iso` is accepted (`Model`, `Model(channel=...)`, `data.catalogue`, `data.load`), `ElectroNorm` for
      `elec_norm`, `sc.available_channels()`, and datasets found by words of their description (`data.catalogue(iso, match=...)`, `data.load(iso, "saphir 98 tot")`).
      All numbers keep working and all old results are unchanged. Not done: the HTTP API, the web page and the command line still take the numbers only; descriptive
      names for the observables (`"S"`, `"C_xp"`, ...) would need physics-accurate descriptions from the authors
- [x] Per-dataset χ² of the model against the data (`Dataset.predict(model)`, `Dataset.chi2(model)`). It is a plain χ² on the published errors; the C++ `ChiSquared` (ROOT layer, with its polarization weighting) is not reproduced yet

### Plotting

- [x] `strangecalc.plot` helpers on matplotlib: `curve` (model) and `data` (points with error bars) on the same axes
- [x] Citation in the legend (`plot.data(..., cite=True)`) and LaTeX labels for every observable
- [x] Retire ROOT plotting from the public interface: `MakeGraph` (`TStrangeModel`, `TDataset`, `TAveragedObservable`) exists
      only in the ROOT build (the ROOT-free build, Python, WebAssembly and the container never see it) and is marked
      unmaintained, as is `strangeViewer`, which neither CMake nor CI builds. Whether to archive `strangecalc-viewer`
      stays open (phase 5, repo split)

### Validation notebook

A physics sanity check on top of the numerical regression tests: the regression tests prove the port equals the
2014 binary, the notebook shows the models still describe the data and the published figures.

- [x] First version of `notebooks/validation.ipynb`: p(γ,K⁺)Λ σ vs SAPHIR 1998, dσ/dΩ vs CLAS 2009 at six energies, Σ vs GRAAL 2006, and a χ²/N table over all K⁺Λ photoproduction datasets, for RPR-2011, RPR-2007 and the background-only model
- [x] Figures of the Ghent papers in `notebooks/validation.ipynb` (parts A to D), each drawn with the models of the package, at the kinematics of the
      printed figure and with the same data sets, and checked by eye against the paper:
      - RPR-2011 (PRC 86, 015212): Fig. 11 (dσ/dΩ at nine energies, RPR-2011 and Regge-2011), Fig. 12 (Σ, P, T), Fig. 13 (C_x, C_z, O_x', O_z'),
        Fig. 5 (Σ at 16 GeV and P at 5 GeV, SLAC and DESY), Fig. 14 (σ_T + εσ_L, CEA and Cornell; ε = 0.85 and cos θ = 1
        inferred from the data files and the printed curves, and the left panel's "Q² = 2.9" is Q² = 0.29), Fig. 15 (σ_T and σ_L in electroproduction, CLAS)
      - RPR-2007 (PRC 73, 045207 and PRC 75, 045204): forward-angle dσ/dt at 5 to 16 GeV for K⁺Λ and K⁺Σ⁰, Σ at 16 GeV, P at 5 GeV, and the energy
        dependence of dσ/dΩ in cos θ bins (K⁺Λ and K⁺Σ⁰, CLAS)
      - VR-2014 pions (PRC 89, 025203): Fig. 4 (Q² dependence at forward angles, CEA), Fig. 5 (DESY, π⁺ and π⁻), Fig. 6 (σ_L, σ_T, σ_TT, σ_LT, JLab), Fig. 7 (model-only
        predictions for the Fπ experiment at 12 GeV) and Fig. 8 (dσ_U/dt at high −t against CLAS '13, 20 settings, ε from the data file)
      - VR-2014 K⁺Λ (PRC 89, 065202): Figs. 1 and 2 (dσ/dΩ and P against W above 2.6 GeV, CLAS), Fig. 4 (Cornell), Fig. 5 (CLAS '13 σ_U, σ_LT, σ_TT, σ_LT'; the
        data files hold dσ/dΩ, converted to dσ/dt), and the model-only predictions of Figs. 6 and 7 (Fig. 3 is a diagram)
      - not reproduced: RPR-2011 Fig. 16 (frame conventions of the transferred polarization to be mapped),
        the variant comparisons of the RPR-2007 papers (one parameter set per channel ships), and the dotted "VR without R-P" variant of the
        VR-2014 K⁺Λ Figs. 4 and 5, the KM and cKM models of the pion paper, and the VR model with a strong hadronic form factor (dash-dotted curve of its
        Fig. 8), none of which is part of the package
      - found on the way: in VR-2014 Fig. 4 the printed σ_LT curve is the one with `elec_norm=0` although the data files declare convention 1;
        `regge-2007` equals `rpr-2007-background` exactly, `regge-2011` is the paper's Regge-2011 and differs from `rpr-2011-background`
      - dropped for now (2026-11-30; the code is not under active development, revisit if there is interest): pion photoproduction with VR-2014.
        The model computes it (channels 8 and 10, pinned by reference cases), but the pion paper's figures are all electroproduction and the
        package has no pion photoproduction data, so a figure would need either data (to add to `share/data`) or a model-only plot
- [x] Choose the exact figures, from the papers' own figures (open question 3): settled 2026-11-30, the figures in parts A to D of the
      notebook are the set (the ones listed above as not reproduced are not part of it); compared qualitatively with the published curves
- [x] Execute the notebook in CI (the `python` job runs it with `nbconvert` and uploads the HTML as an artifact), so it cannot rot
- [x] Publish the rendered HTML on GitHub Pages (2026-11-30): `pages.yml` executes the notebook and publishes it with the calculator at
      <https://wcosyn.github.io/strangecalc/validation/> (the page footer links to it); it redeploys when `notebooks/`, `python/` or the library change
- [x] Cross-check inside the notebook that the Python curves equal the CLI results for a few points (section 5: three cases,
      photo, background-only with polarizations, electroproduction; agreement about 2e-5, the limit of the engine's five printed digits)

## Phase 3: A safe web calculator

Split the site into a **static front-end** and a **tiny compute API**:

- [x] **API:** `api/` (FastAPI) on the Phase 2 Python package, with its own image (`Dockerfile.api`, `python:slim`
      plus the wheel; the scratch image stays the CLI). `GET /models`, `GET /health`, `POST /calculate` (JSON, or
      CSV with `?format=csv`). It:
  - validates every parameter against a whitelist and numeric ranges (pydantic schema + model catalogue)
  - never builds a shell command; it calls the library directly
  - runs each calculation in a worker process, because the library keeps global state and calls `exit()` on some
    errors: a hung calculation is killed after a timeout (504), a crash gives a clean 400
  - limits: 5000 grid points and 12 observables per request, a timeout (`STRANGECALC_TIMEOUT`), and a per-client
    rate limit held in memory (`STRANGECALC_RATE`). Behind a proxy that is per instance only, so put a real limit
    in front of a public deployment
  - 20 tests in `api/tests`, a `api` CI job that also builds the image and calls it
- [x] **Front-end:** `web/`, a static page (plain JS, Plotly) replacing the old form; see `web/README.md`
  - [x] plot results in the browser (Plotly): one plot per observable, one curve per value of a second scanned variable
  - [x] CSV download, and a table
  - [x] cite the papers for each model (links from the old page, plus the asymmetry conventions paper)
  - not carried over: list domains, synchronized lists, step size (range = number of steps only)
  - the electroproduction explanations (what is plotted: **no plotted cross section contains ε**; the formula and the normalization
    convention; the flux, which is Hand's, K = (W² − M²)/2M, read from the code; the formulas of the six recoil polarizations and
    ε from the beam energy) are on the page, and the lepton kinematics are asked for only by the observables that depend on ε
    (dσ_U and the polarizations; the page had wrongly asked for the primed interference cross sections too); 12 tests pin the facts
  - electroproduction offers the 13 observables of the old site; the first version wrongly listed `totcs` and `diffcs`, which the
    library does not implement (it exits), so switching reaction and pressing Calculate failed. Fixed in the catalogue, the page
    (a valid default is selected when the reaction changes) and the error message (the library's reason, not "exit(1)")
  - units on every plot axis, table header and CSV header; the energy of electroproduction is labelled as the virtual photon's
    (E<sub>γ*</sub>: lab = ν, cm), which the library treats consistently; each kinematic block says that its radio buttons are
    alternative ways to give one quantity (so they cannot conflict) and a live summary states what is plotted against what; clear
    messages when no point is physical; the two electroproduction normalization conventions are spelled out (they differ by √2)
- [x] Deploy the page automatically: `.github/workflows/pages.yml` publishes `web/` with the WebAssembly module to GitHub Pages on every
      push to `main` that touches it (live: <https://wcosyn.github.io/strangecalc/>, checked with the browser test against the live URL)
- ~~Host the API~~ not planned (maintainer's decision, 2026-11-30): the page calculates in the browser, `pip install` and the container cover the other uses; the image `Dockerfile.api` is there for anyone who wants to host it (the repository variable `STRANGECALC_API_URL` adds a hosted API to the page as a fallback)
- [x] Retire the old PHP: it is not part of this repository (kept only in the private archive), never deploy it

Hosting options for the API container, easiest first:

| Option | Cost | Admin effort | Notes |
|---|---|---|---|
| **Hugging Face Spaces** (Docker Space) | free tier | almost none | Deploys straight from a git repo; popular for scientific demos. Sleeps when idle, so the first request after a pause is slow. |
| **Google Cloud Run** / Fly.io / Render | free tier or a few $/month | low | Deploy straight from the `ghcr.io` image with a GitHub Action; scales to zero. |
| University VM (UGent / FIU) | free to us | medium–high | Needs someone responsible for OS patches. This is exactly the failure mode that ended the old site, so it's the least preferred. |

**Suggested default:** front-end on GitHub Pages, API on Hugging Face Spaces or Cloud Run. There is no server for
anyone to patch.

## Phase 4 (optional): Fully static, no backend

Run the model **in the browser** through WebAssembly (Emscripten), so the whole site lives on GitHub Pages and
nothing needs hosting. **A time-boxed spike (see [wasm/](wasm/README.md)) shows it works and is easy:** GSL and the
calculator compile to WebAssembly with no source changes, all 107 reference cases pass under Node, a reference case
reproduces in headless Chrome, it is 1.25 to 1.5 times slower than native, and the download is about 350 kB. A forced
library `exit()` ends only that instance, so one instance per request in a web worker is safe.

- [x] Spike: build the ROOT-free core with Emscripten (GSL for WebAssembly), embed the model files in the virtual file
      system, run the reference cases (`wasm/`)
- [x] Understand why a calculation opens experimental-data files: model initialisation loads the datasets the model was
      fitted to, and skipping that changes some results (0.2 % in channel 3). The browser build ships the 21 files (35 kB)
      all models need, found by `wasm/list-data-files.py`
- [x] Return arrays from a thin C entry point instead of parsing the printed table: `core/CoreModel.h` is shared by the
      Python module and the WebAssembly module (`wasm/src/sc_wasm.cpp`); 210 vector cases match native Python at 1e-12
- [x] Worker wrapper (`web/worker.js`, `engine.js`): one instance per request, chunks of 250 points for progress, cancel and a
      timeout by terminating the worker, library errors turned into readable messages
- [x] Drive the same front-end from the worker (`web/compute.js` is a port of the API's grid and unit logic; the page
      uses WebAssembly when `wasm/strangecalc.wasm` is published and the API otherwise). Checked against the API's results
      (`web/tests/compute-node.mjs`) and in real Chrome (`web/tests/e2e.py`)
- [x] CI (`wasm` job in `ci.yml`): builds GSL and the module in the pinned emsdk container, replays the 107 reference cases
      under Node, checks the module against native Python (210 cases) and the page logic against the API (12 requests),
      runs the page in real Chrome, and checks that the generated files (data-file list, model catalogue) are current.
      `pages.yml` builds the module and publishes `web/` with it to GitHub Pages; the API URL is now optional

Estimate for the rest: 2 to 4 days. A cheaper alternative, **precomputed grids** served as static JSON with interpolation
in the browser, is easy to host but limits which kinematics users can ask for, so it is less attractive.

## Phase 5: Opening it up

- [x] **Authors and licensing.** The authors' source files carried GPL-2.0-or-later headers but the top-level `COPYING` referenced by the
      old `configure.in` was missing. Done before going public:
  - [x] confirm the license with the authors: **GPL-2.0-or-later** agreed 2026-11-29 (`strangecalc-wrapper/AUTHORS`: T. Corthals, L. De Cruz, D. Ireland,
        S. Janssen, P. Vancraeyveld, T. Vrancx; plus J. Ryckebusch as group lead)
  - [x] added `LICENSE` (GPL-2 text), `SPDX-License-Identifier: GPL-2.0-or-later` lines in the 98 code files that had no header,
        `CITATION.cff` (licence, the six model papers under `references`) and README sections *Licence* and *Acknowledgements*
        (drafted wording). The maintainer (W. Cosyn, FIU) was added as first author and contact, with affiliations, the e-mail addresses of W. Cosyn and J. Ryckebusch and the ORCID iD of W. Cosyn, on 2026-11-30. The author list and the acknowledgement wording (with the NSF grant PHY-2239274, the data providers and HEPData) were confirmed by the authors on 2026-11-30 (J. Ryckebusch for the Ghent authors; D. Ireland confirmed on 2026-12-02 that he is fine with being listed as an author)
- [x] Made the repository public (2026-11-29), at the maintainer's decision, before the authors' replies; the author list and the acknowledgements were confirmed on 2026-11-30, the question of redistributing the experimental data in the repository, the packages and the web page was settled on 2026-12-02 (maintainer: fine); the nine datasets that were open then are all identified since 2026-11-30
- [x] Branch protection on `main` (2026-11-29) in all three repositories: no force-push or deletion, pull request required, the 13 CI jobs required in `strangecalc`
- [x] Publish the web calculator on GitHub Pages
- [x] Archive a release on Zenodo to get a DOI (2026-12-02): release `v11.0.0` (the first; `pyproject.toml`, the Python package, CMake and
      `CITATION.cff` say 11.0.0; 10.3 was the 2014 version) is archived as [10.5281/zenodo.24761634](https://doi.org/10.5281/zenodo.24761634); the concept DOI for all
      versions is [10.5281/zenodo.24761633](https://doi.org/10.5281/zenodo.24761633), used in `CITATION.cff`. Zenodo builds the record from `CITATION.cff` (authors, ORCID,
      affiliations, licence, abstract). A tag also runs the container workflow (`:11.0.0`, `:11.0`) and the wheels workflow (artifacts only)
- [x] Publish the Python package on PyPI (2026-12-02): <https://pypi.org/project/strangecalc/>, `pip install strangecalc`. A `publish` job in `wheels.yml`
      runs on `v*` tags (only in this repository), checks the release set (25 wheels and the sdist of the tag's version) and uploads with PyPI
      trusted publishing (no token) after the maintainer approves the `pypi` environment (required reviewer, only `v*` tags may deploy). The first
      PyPI release is 11.0.1, not 11.0.0: the metadata of an uploaded release cannot be changed and the 11.0.0 wheels lack it (authors, URLs,
      classifiers). Verified from PyPI in a clean environment: the wheel installs, the total cross section at 1.5 GeV equals the 2014-pinned value
- [x] Release 11.1.0 (2026-12-04): the names for the numeric codes (`Channel`, `ElectroNorm`, datasets by words) and the new author metadata; Python-only changes since 11.0.1,
      so a minor version. Zenodo [10.5281/zenodo.24849698](https://doi.org/10.5281/zenodo.24849698) (the record carries De Cruz's new affiliation and the ORCIDs), PyPI 11.1.0 (25 wheels and the sdist, approved
      in the `pypi` environment), container image `:11.1.0`. Verified from PyPI in a fresh environment: the named channels, the dataset lookup by words and
      `ElectroNorm` work from the published wheel
- [ ] Publish on conda-forge
- [x] Decide whether to keep `strangecalc-viewer` (a ROOT GUI the website doesn't use): it lives only in `strangecalc-full` (`fitting/viewer`),
      unmaintained; matplotlib and the web page replace it here
- [ ] If the `ssftrac.ugent.be` svn repository was backed up at UGent, restore the history with `git svn` /
      `svn2git` (nice to have, not essential)

## Repository layout: a minimal public repo and a full one (done 2026-11-29)

The public release holds only the calculator; the fitting machinery lives in a separate full version. Both repositories exist
(`wcosyn/strangecalc`, public, and `wcosyn/strangecalc-full`, private); the steps below are how they were made.

- **`strangecalc` (public, primary):** ROOT-free core, CLI, Python package, compute API, web front-end, wheels, the 107
  reference cases, models and text data. Releases, PyPI, the Docker images and GitHub Pages all belong here.
- **`strangecalc-full` (separate repository, not a GitHub fork):** a downstream of `strangecalc` that adds a `fitting/`
  directory (ROOT layer, `ChiSquared`, fitting, `strangecalc-viewer`, the `.root` data builders and aggregates, ROOT CI,
  `Dockerfile.root`). Its `main` is the public `main` plus `fitting/`; it follows with `git merge upstream/main`, which
  should not conflict because `fitting/` is disjoint. Development and contributions happen only in `strangecalc`.
- Rejected: long-lived branches in one repository (the two content sets diverge, users land on the wrong default) and a
  GitHub fork (a fork of a public repository cannot be private, and it implies contributing back).

### What the inventory found (2026-11-26)

The first plan assumed the ROOT-only files could simply move into `fitting/`. They can, but most of the "fitting machinery"
is not in them: it sits inside files the calculator compiles and needs. Facts, measured:

- ROOT-only layer, easy to move: `TDataset`, `TGridded`, `TAveragedObservable` (+ `TMultiModel`, which only `TGridded` uses),
  the rootcling dictionary, the `.root` data aggregates and their builders, `strangecalc-viewer`, `Dockerfile.root`, ROOT CI.
- `strangecalc-wrapper/src/fitting.cpp` (10,411 lines) mixes four things: dataset importers `import_exp_*` and
  `getdatastructure` (~5,500 lines; Python's `data` module uses them, and **model initialisation loads the fitted datasets,
  which cannot be skipped without changing some results by about 0.2 %**), the observable computation `calculate_photo/
  electro/kaoncap_observable` (~3,100 lines: calculator core in a file with the wrong name), chi-squared and parameter
  bookkeeping (~900 lines, called during model setup), and the actual fit driver `fittingprocess`/`insertvertex` (~1,300).
- `simanneal.cpp` (1,074 lines) is referenced from the fit driver in `fitting.cpp`, not from the calculator (it was compiled
  and linked into the ROOT-free library until step 2a). `src/strangecalc.cpp` (the `strangecalc_cli` program) is the interactive fit driver.

So a clean minimal repository needs one extra, purely mechanical step before moving anything: split `fitting.cpp` by
function into `observables.cpp`, `dataset_import.cpp`, `chisquared.cpp` and `fit_driver.cpp` (tests pin every output, so a
wrong move shows up), then `fit_driver.cpp`, `simanneal.cpp`, `strangecalc.cpp` and the ROOT layer can go to `fitting/`.

Steps (each its own pull request, verified with the ROOT-free and the ROOT builds):

- [x] 1. Split `fitting.cpp` into `observables.cpp` (3,280 lines), `dataset_import.cpp` (5,690), `chisquared.cpp` (883) and
      `fit_driver.cpp` (688); no code changes (every non-blank line of the original is in exactly one new file; the only
      additions are the private header `fitting_internal.h` with the shared struct and one declaration). 123/123 tests with and
      without ROOT, 136 Python tests
- [x] 2. Move the fit driver and the ROOT layer into `fitting/`, enabled by a CMake option, in two parts:
  - [x] 2a. The fit driver: `fitting/src/{fit_driver,simanneal,strangecalc}.cpp` + `simanneal.h` and the `strangecalc_chisquared`
        test (`fitting/CMakeLists.txt`, option `STRANGECALC_WITH_FITTING`, default ON; OFF in the wheels, the container and the
        WebAssembly builds, which hold the calculator only). `insertvertex` and `store_vertex_value`, which the calculator itself
        calls, stay in the core as `strangecalc-wrapper/src/vertex.cpp` (they were in `fit_driver.cpp`). The calculator library no
        longer compiles the fit driver or `simanneal`. 124 tests with and without ROOT (123 with fitting OFF), 198 Python tests
  - [x] 2b. The ROOT layer as whole files: `TDataset`, `TGridded`, `TAveragedObservable`, `TMultiModel` and the dictionary
        LinkDef (`fitting/src`), the `.root` aggregates and their builders (`fitting/data`), `strangecalc-viewer` (`fitting/viewer`),
        `Dockerfile.root` (`fitting/Dockerfile.root`) and the ROOT-only test programs (`fitting/tests`). Decision: the
        `#ifndef STRANGECALC_NO_ROOT` parts of `TStrangeModel`/`TStrangeCalc` stay in the core. A ROOT build
        (`STRANGECALC_WITH_ROOT=ON`) compiles the layer from `fitting/src` and stops with an error when `fitting/` is missing; the
        ROOT-free calculator does not need it. 124 tests with and without ROOT
- [x] 3. Decide the rest (proposal, 2026-11-29; `tools/split-manifest.py` classifies every tracked file and fails on an
      unclassified one; `--list public` is the path list for step 4). Counts: 744 public, 76 `strangecalc-full` only, 22 private.
  - **Private repo only (neither new repo):** `legacy/old-site` (its `submit.php` is remote command execution) and
    `legacy/legacy-deploy` (the server configuration snapshot), `initial_plan.txt` (working notes with local paths) and
    `.vscode/` (now untracked and ignored). They stay here as provenance.
  - **Public:** `reference/` complete, including `run_reference.sh` and `tools/unbuf.c`: the 107 reference outputs are the ground
    truth and the script documents how they arose, but only someone with the 2014 disk image can rerun it, which the README
    says; `strangecalc-wrapper/tests/generate_expected.sh` likewise. `website/strangecalc-site/` (the `strangeCalculator` CLI
    used by tests and the container), `tools/`, `notebooks/`.
  - **To edit at step 4 (they mention things the public repo will not contain):** `README.md` (the `fitting/` and `legacy/`
    rows and the svn provenance table), `CLAUDE.md` (structure, the CI-is-manual note, test counts), `ROADMAP.md` (split
    section), the `legacy` guard in `ci.yml` (moot without `legacy/`), and `fitting/` mentions in CMake comments.
  - **History (decided 2026-11-29: filter, not a fresh commit):** the current history contains the legacy site,
    `initial_plan.txt` and a personal e-mail address in 64 commits. At step 4 filter it to the public paths
    (`git filter-repo --paths-from-file <(tools/split-manifest.py --list public)`, run on a fresh clone, never on this
    repository) and map the author address to the GitHub no-reply address with a mailmap. `strangecalc-full` is then built
    from the filtered public history plus `fitting/` (its own filtered history). Filtering rewrites every commit hash, so
    PR numbers and hashes quoted in this repository will not match the new repositories.
- [x] 4. Created `strangecalc` from the history of the private development repository filtered to the public paths (2026-11-29), with the author
      address mapped to the GitHub no-reply address. It started **private** and was made public the same day
      (phase 5); the author list and the acknowledgements were confirmed by the authors on 2026-11-30 (licence agreed 2026-11-29)
- [x] 5. Created `strangecalc-full` (this repository plus `fitting/`, `strangecalc` as its `upstream` remote); the ROOT CI lives there (private; its first run passed on ROOT 6.32 and 6.38)

### Working with two repositories (after step 5)

Two normal clones, side by side in one parent folder (its location differs between machines; `<dir>` below). A VS Code workspace file
in `<dir>` that opens the parent folder shows both clones (and the archive, if cloned there) in Source Control:

```
<dir>/strangecalc/        origin = strangecalc (public)
<dir>/strangecalc-full/   origin = strangecalc-full, upstream = strangecalc (fetch only)
<dir>/GhentExclusive/     origin = GhentExclusive (archive, optional)
```

| You are working on | Work in | Branch and pull request in |
|---|---|---|
| calculator, Python, API, web, WebAssembly, wheels, data tables, docs | `strangecalc` | `strangecalc` |
| fit driver, ROOT layer, `.root` data, viewer (`fitting/`) | `strangecalc-full` | `strangecalc-full` |

`strangecalc-full` is a complete copy of `strangecalc` plus `fitting/`, so it builds and tests everything on its own; open it when you
need the fit program or the ROOT build (separate build directory in each clone). **Never change shared files in `strangecalc-full`**:
make that change in `strangecalc`, merge it, then bring it over.

Setup and sync of `strangecalc-full`:

```bash
# once per clone (git clone creates only origin); the push URL is disabled so nothing private can be pushed to the public repository
git clone https://github.com/wcosyn/strangecalc-full.git <dir>/strangecalc-full && cd <dir>/strangecalc-full
git remote add upstream https://github.com/wcosyn/strangecalc.git
git remote set-url --push upstream NO_PUSH_use_strangecalc_repo
gh repo set-default wcosyn/strangecalc-full   # otherwise gh targets the public repository (it prefers a remote named upstream)

# after changes have been merged in strangecalc: main is protected, so the merge goes through a pull request
git fetch --multiple upstream origin
git switch -c sync-<topic> origin/main
git merge upstream/main                  # a merge, never a rebase; no force-push
git push -u origin sync-<topic>          # open a PR to main; the two ROOT jobs of ci-root.yml must pass
```

Merge the sync PR with a merge commit (not squash or rebase), so the upstream commits keep their hashes and the next sync stays clean.

`fitting/` is disjoint from everything the public repository changes, so the merge should not conflict. If it does, a shared file was
edited in `strangecalc-full`: move that change to `strangecalc`. CI: the public repository runs the full matrix (wheels on Linux,
macOS and Windows, API, web, WebAssembly, container); `strangecalc-full` needs only Linux with ROOT. The private `GhentExclusive`
repository stays as the archive (history, the legacy site, working notes) and receives no further development once step 4 is done.

## Open questions for you

1. Can someone at UGent confirm whether the `ssftrac` svn repository (with full history) still exists?
2. ~~Who will "own" the hosted service?~~ For now the repositories and the Pages site are under the maintainer's GitHub account (`wcosyn`); moving them to a GitHub organisation later is a transfer, and the Pages URL would change.
3. ~~Which papers and figures should the validation notebook reproduce?~~ Settled 2026-11-30: the figures in parts A to D of the notebook.
   RPR-2011 is cited as Phys. Rev. C 86, 015212
   (arXiv:1205.2195) together with the earlier short version, Phys. Rev. Lett. 108, 182002 (arXiv:1111.6511) (decided 2026-11-29; the
   source comment in `TMultiModel.cpp` names both); the other model papers, and which of their figures best demonstrate a correct port, should be
   chosen with the authors. Which observables and kinematic ranges matter most to the community also sets the
   priorities for the web calculator's defaults.
4. ~~Should the RPR fitting machinery be part of the public release?~~ No: the public repository is the calculator; fitting lives in the separate `strangecalc-full` repository (private for now).
5. Python API naming and scope: is a thin calculator API enough, or should it also expose fitting and the
   experimental database?
