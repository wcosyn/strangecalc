# The command-line program and the container image

`strangeCalculator` is the program the old strangecalc website called for every request. It reads its arguments, evaluates the model and
prints a plain-text table. It is built from `website/strangecalc-site/` with the rest of the project and is the only thing the small
container image contains. For scripting from Python use [`strangecalc.Model`](../python/README.md) instead; this page is for the command line,
the container, and for reading the reference results in `reference/` (each is the output of the 2014 binary for one argument string).

## Running it

```bash
cmake -S . -B build -DSTRANGECALC_WITH_ROOT=OFF && cmake --build build -j
export STRANGECALC_DATA=strangecalc-wrapper/share          # where models/ and data/ are (not needed after `cmake --install`)
build/website/strangecalc-site/strangeCalculator type=photo iso=1 model=rpr-2011 obs=totcs energy-var=wlab,1.5,2.0,steps:4
```

```
    E_&#947,lab                &#963
      (GeV)             (&#956b)
 ----------       ----------
 1.5000e+00       1.8606e+00
 1.6667e+00       1.6624e+00
 1.8333e+00       1.4595e+00
 2.0000e+00       1.1933e+00
```

The first two lines are the column names and units. They contain HTML entities (`&#947` is γ, `&#963` is σ) because the old web page put the
table in a `<pre>` block. Numbers are in scientific notation, energies in GeV, cross sections in μb. The library also prints informational
lines on stderr, which you can discard with `2>/dev/null`.

## Arguments

Arguments are `key=value` words in any order. Required: `type`, `iso`, `model`, `obs`, `energy-var`, and `angular-var` for every observable
except `totcs`.

| key | values | meaning |
|---|---|---|
| `type` | `photo`, `electro` | photoproduction or electroproduction |
| `iso` | 1, 2, 3, 8, 10 | isospin channel, a number (1 = p(γ,K⁺)Λ, 2 = p(γ,K⁺)Σ⁰, 3 = p(γ,K⁰)Σ⁺, 8 = p(γ,π⁺)n, 10 = n(γ,π⁻)p; the program takes the numbers only, `strangecalc.Channel` names them in Python) |
| `model` | `rpr-2011`, `rpr-2007`, `VR-2014`, `regge-2011`, `regge-2007` | parameter set, as in `strangecalc.available_models()` |
| `pure-background` | `true` | background-only version of the model (no resonances) |
| `obs` | comma-separated names | observables, as in `strangecalc.OBSERVABLES` (e.g. `totcs`, `diffcs`, `P`, `diff_t,diff_l`) |
| `ang-diff` | `Omega` (default), `t` | cross sections per solid angle (μb/sr) or per t (μb/GeV²) |
| `elec-norm` | `0` (default), `1` | normalisation convention of the electroproduction interference cross sections |
| `energy-var` | variable spec, see below | one of `wlab`, `w`, `wcm`, `s` |
| `angular-var` | variable spec | one of `costhkcm`, `t`, `u` |
| `Q2-var` | variable spec | `qsquared` (electroproduction) |
| `electron-var` | variable spec | `epsilon` or `electronEnergy` (GeV), needed only by `diff_t+l` and the recoil polarisations |
| `sync-lists` | `true` | pair the entries of the lists elementwise instead of taking all combinations |

**Variable specifications** have the form `name,value...`:

| form | example | meaning |
|---|---|---|
| one value | `energy-var=wlab,1.5` | a single point |
| `min,max,steps:N` | `wlab,1.5,2.0,steps:4` | N equally spaced points from min to max |
| `min,max,intervals:dx` | `wlab,1.2,2.0,intervals:0.4` | points with spacing dx (here 1.2, 1.6, 2.0) |
| `v1,v2,...,list` | `costhkcm,-0.5,0.5,list` | exactly these values |

The table has one row for every combination of the variables (or every list position with `sync-lists=true`). **Unphysical points are
left out of the table**, so the number of rows can be smaller than the grid.

Units and conventions: energies in GeV, `s`, `Q2`, `t`, `u` in GeV². **On the command line `t` and `u` are given as positive numbers
(−t and −u), and the table prints them that way;** the Python interface uses the true negative values.

## More examples

```bash
# two observables at two angles
strangeCalculator type=photo iso=1 model=rpr-2011 obs=diffcs,P energy-var=wlab,1.5 angular-var=costhkcm,-0.5,0.5,list
```

```
    E_&#947,lab          cos&#952_cm         d&#963/d&#937_cm                P
      (GeV)                           (&#956b/sr)
 ----------       ----------       ----------       ----------
 1.5000e+00      -5.0000e-01       5.6091e-02       5.4213e-01
 1.5000e+00       5.0000e-01       2.0979e-01      -4.0403e-01
```

```bash

# dσ/dt for the background-only model, at -t = 0.3 GeV²
strangeCalculator type=photo iso=1 model=rpr-2011 pure-background=true obs=diffcs ang-diff=t \
    energy-var=wlab,1.5,list angular-var=t,0.3,list

# pion electroproduction: transverse and longitudinal cross sections
strangeCalculator type=electro iso=8 model=VR-2014 obs=diff_t,diff_l energy-var=w,2.0 angular-var=costhkcm,0.5 Q2-var=qsquared,1.0

# an observable that needs the lepton kinematics
strangeCalculator type=electro iso=1 model=rpr-2011 obs=diff_t+l energy-var=w,1.9 angular-var=costhkcm,0.0 \
    Q2-var=qsquared,0.5 electron-var=epsilon,0.6
```

Electroproduction has no `totcs` or `diffcs`. Which electroproduction observables depend on ε, and what `elec-norm` changes, is explained in the Python guide
and on the web page.

## Errors

A malformed argument list stops the program with an `ERROR:` line and exit status 1, for example
`ERROR: the observable 'diffcs' needs an angular variable (angular-var=...)`, or, for a model that does not exist,
`ERROR: TStrangeCalc::TStrangeCalc: Could not open file:'fit_specification'`.

## The container image

The image is published as **`ghcr.io/wcosyn/strangecalc`** (public, no login needed; amd64). `:latest` and `:main` follow `main`, `:sha-<commit>`
pins one build, and release tags `vX.Y.Z` will add `:X.Y.Z` and `:X.Y` (`.github/workflows/container.yml`). `docker build -t strangecalc .` builds
the same image locally. It is a **13 MB** image `FROM scratch`: one statically linked `strangeCalculator` plus the models and data,
running as an unprivileged user (uid 10001) with `STRANGECALC_DATA` already set and the program as the entry point. The build runs the test
suite (including the 107 reference cases) before it assembles the image. Everything after the image name is passed to the program:

```bash
docker run --rm ghcr.io/wcosyn/strangecalc type=photo iso=1 model=rpr-2011 obs=totcs energy-var=wlab,1.5,2.0,steps:3
docker run --rm strangecalc type=photo ...          # the same with a locally built image
```

The image contains no shell and no Python. For an HTTP service use the API image described in [`api/README.md`](../api/README.md); the ROOT
variant of the image (about 4 GB, with the fitting tools) is part of the separate `strangecalc-full` repository.
