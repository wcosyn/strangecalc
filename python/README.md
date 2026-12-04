# strangecalc (Python)

Python interface to the Ghent strangecalc kaon and pion photo- and electroproduction models: the Regge-plus-resonance models
**RPR-2007** and **RPR-2011** for K⁺Λ, K⁺Σ⁰ and K⁰Σ⁺, and the **VR-2014** model for K⁺Λ and pion production. It calls the same C++ code as
the old web service, so the numbers are those of the original 2014 binary (checked on 107 reference cases, see the main README).

```python
import numpy as np, strangecalc as sc

m = sc.Model("rpr-2011", iso=1)                                   # p(γ,K⁺)Λ; also sc.Model("rpr-2011", channel="K+Lambda"), see "Channels by name"
m.observable("diffcs", wlab=1.5, costhkcm=np.linspace(-1, 1, 5))  # μb/sr
# array([0.0209, 0.0561, 0.1172, 0.2098, 0.5114])
```

The package also ships the experimental data the models were fitted to (155 datasets, each linked to its paper) and small plotting
helpers. What follows is the whole interface.

## Install

From [PyPI](https://pypi.org/project/strangecalc/):

```bash
pip install strangecalc            # a binary wheel; numpy is the only Python dependency
pip install "strangecalc[plot]"    # adds matplotlib for strangecalc.plot (pandas is optional, for Dataset.to_frame)
```

Wheels exist for CPython 3.10 to 3.14 on Linux (x86-64 and arm64), macOS (Intel from macOS 14, Apple silicon from macOS 15) and Windows
(x86-64). On other platforms, or an older macOS, pip builds the source distribution, which needs a C++17 compiler, CMake and GSL (no ROOT);
the same applies to an install from a clone of the repository (`pip install .`, `pip install ".[plot]"`). The wheel bundles the models and
data (`strangecalc/share`); set `STRANGECALC_DATA` to use another copy.

## Models and channels

`sc.available_models()` lists what is installed, `{model name: [isospin channels]}`:

| `name` | channels (`iso`) | what it is |
|---|---|---|
| `"rpr-2011"`, `"rpr-2011-background"` | 1 | RPR-2011 for p(γ,K⁺)Λ; the second is its Regge background without resonances |
| `"rpr-2007"`, `"rpr-2007-background"` | 1, 2, 3 | RPR-2007 for K⁺Λ, K⁺Σ⁰, K⁰Σ⁺; and the background-only version |
| `"VR-2014"` | 1, 8, 10 | Vrancx–Ryckebusch high-energy model: K⁺Λ (1), p(γ,π⁺)n (8), n(γ,π⁻)p (10) |
| `"regge-2011"` | 1 | the Regge background model "Regge-2011" of the RPR-2011 paper (the dashed curves of its figures); it is not the same as `"rpr-2011-background"` |
| `"regge-2007"` | 1, 2, 3 | gives exactly the same numbers as `"rpr-2007-background"` (checked on all three channels for dσ/dΩ, Σ, P and T) |

Isospin channels of a `Model`: **1** = p(γ,K⁺)Λ, **2** = p(γ,K⁺)Σ⁰, **3** = p(γ,K⁰)Σ⁺, **8** = p(γ,π⁺)n, **10** = n(γ,π⁻)p. The experimental
data catalogue has a few more channels (4, 5 and 6, for example n(γ,K⁺)Σ⁻ in channel 6) for which there is no `Model`. A background-only
model is chosen either by name (`"rpr-2011-background"`) or with `pure_background=True`.

```python
sc.Model("rpr-2007", iso=2)                                  # photoproduction (default)
sc.Model("VR-2014", iso=8, reaction="electro")               # electroproduction
sc.Model("rpr-2011", iso=1, pure_background=True)            # no resonances
sc.Model("rpr-2011", iso=1, ang_diff="t")                    # dσ/dt (μb/GeV²) instead of dσ/dΩ (μb/sr)
```

### Channels by name

The channel numbers are the library's own. `sc.Channel` gives them names (an `IntEnum`, so every number still works and `sc.Channel.GP_TO_KPLUS_LAMBDA == 1`);
`GP` and `GN` mean a photon on a proton or on a neutron:

| `iso` | `sc.Channel.` | reaction | | `iso` | `sc.Channel.` | reaction |
|---|---|---|---|---|---|---|
| 1 | `GP_TO_KPLUS_LAMBDA` | p(γ,K⁺)Λ | | 6 | `GN_TO_KPLUS_SIGMAMINUS` | n(γ,K⁺)Σ⁻ |
| 2 | `GP_TO_KPLUS_SIGMA0` | p(γ,K⁺)Σ⁰ | | 7 | `GP_TO_PI0_P` | p(γ,π⁰)p |
| 3 | `GP_TO_K0_SIGMAPLUS` | p(γ,K⁰)Σ⁺ | | 8 | `GP_TO_PIPLUS_N` | p(γ,π⁺)n |
| 4 | `GN_TO_K0_LAMBDA` | n(γ,K⁰)Λ | | 9 | `GN_TO_PI0_N` | n(γ,π⁰)n |
| 5 | `GN_TO_K0_SIGMA0` | n(γ,K⁰)Σ⁰ | | 10 | `GN_TO_PIMINUS_P` | n(γ,π⁻)p |

(11 and 12 are the kaon-capture reactions K⁻p → γΛ and γΣ⁰ of the library; they are not available in the Python package. Not every channel has a
model or data: `sc.available_channels()` lists the channels of every model as `Channel` members.) Wherever `iso` is accepted, a number, a `Channel` or a name as text
works, and `Model` also has a `channel=` keyword; the attributes stay `model.iso` (the number) and `model.channel`:

```python
sc.Model("rpr-2011", iso=1)                                  # the numbers keep working
sc.Model("rpr-2011", sc.Channel.GP_TO_KPLUS_LAMBDA)          # a name ...
sc.Model("rpr-2011", channel="K+Lambda")                     # ... or text: "K+Lambda", "pi+n", "p(g,K+)Lambda", "p(γ,K⁺)Λ", "γ p → K⁺ Λ", ...
sc.Channel.parse("pi- p").label                              # 'n(γ,π⁻)p'; .reaction 'γ n → π⁻ p', .target 'n', .ascii_label 'n(g,pi-)p'
```

A `Model` loads in a fraction of a second and every call is vectorised (200 points take milliseconds to a few tens of milliseconds), so build it once and
pass arrays.

## Observables

`m.observable(name, **kinematics)` evaluates one observable; `m.table([names], **kinematics)` several at the same points and returns
`{name: array}`. `sc.OBSERVABLES` is the catalogue, `{"photo": (...), "electro": (...)}` (41 and 13 names).

**Kinematics** are keyword arguments, numbers or numpy arrays that broadcast against each other:

| keyword | meaning | unit |
|---|---|---|
| `wlab` | photon lab energy | GeV |
| `w` or `wcm` | invariant mass (cm energy) | GeV |
| `s` | squared invariant mass | GeV² |
| `costhkcm` | cosine of the kaon (pion) angle in the cm frame | |
| `t`, `u` | Mandelstam variables (the true, negative values) | GeV² |
| `qsquared` | virtuality Q² of the photon (default 0 = real photon) | GeV² |
| `epsilon` or `beam_energy` | lepton kinematics, electroproduction only | , or GeV |

Give **exactly one energy variable** and, except for `totcs`, **one angle variable**. Points outside the physical region come back as
`nan`; the result has the broadcast shape.

```python
m.observable("totcs", wlab=np.linspace(1.0, 2.5, 4))              # [1.518, 1.861, 1.193, 0.715] μb
m.observable("P", wlab=1.5, t=[-0.2, -0.5])                       # recoil polarisation at two t values
m.observable("diffcs", wlab=0.9, costhkcm=0.0)                    # below threshold -> nan
m.table(["S", "P", "T"], wlab=1.5, costhkcm=[-0.5, 0.5])          # {'S': array([...]), 'P': ..., 'T': ...}
m.observable("diffcs", wlab=1.5, t=-0.3, ang_diff="t")            # override the model's differential for one call (μb/GeV²)
```

**Photoproduction** (`reaction="photo"`):

- `totcs` total cross section (μb); `diffcs` differential cross section (μb/sr, or μb/GeV² with `ang_diff="t"`)
- the single and double polarisation observables `S` (beam asymmetry Σ), `T`, `P`, `E`, `F`, `G`, `H`
- further double-polarisation observables `C_x`, `C_z`, `O_x`, `O_z`, `T_x`, `T_z`, `L_x`, `L_z` and their primed versions (`C_xp`, ...)
- the 16 real and imaginary parts of the amplitudes `a1_R`, `a1_I`, ... `a4_I` and `h1_R`, ... `h4_I` (the code's naming of the transversity
  and helicity amplitudes; see Phys. Rev. C 87, 055205, [arXiv:1303.2936](https://arxiv.org/abs/1303.2936), for the conventions)

Asymmetries, polarisations and the normalised amplitudes are dimensionless.

**Electroproduction** (`reaction="electro"`): virtual-photon cross sections `diff_l`, `diff_t`, `diff_t+l`, the interference cross sections
`diff_tl_unpol`, `diff_tt_unpol`, `diff_tl_epol`, `diff_tt_epol`, and the recoil polarisations `induced_pol_y`, `induced_pol_n`,
`transf_pol_x`, `transf_pol_z`, `transf_pol_l`, `transf_pol_t`. Electroproduction has no `totcs` or `diffcs` (the library refuses them).

- Only **`diff_t+l`** (dσ_U = dσ_T + ε dσ_L) and the **six recoil polarisations** depend on the lepton kinematics: give `epsilon=...` or
  `beam_energy=...` (GeV), not both. The other cross sections need neither.
- `elec_norm=1` selects the other normalisation of the interference cross sections (it moves a factor √2 in `diff_tl_unpol` and `diff_tl_epol`, and nothing else; see the web page's explanation).
  The two conventions have names, `sc.ElectroNorm.NO_SQRT2` (0, the default) and `sc.ElectroNorm.WITH_SQRT2` (1, the usual form): `sc.Model("VR-2014", iso=8, reaction="electro", elec_norm="with_sqrt2")`.
- Cross sections are virtual-photon cross sections in μb/sr normalised with Hand's flux; the flux Γ_v is not applied.

```python
e = sc.Model("VR-2014", iso=8, reaction="electro")
e.observable("diff_t", w=2.0, costhkcm=0.5, qsquared=1.0)                        # 0.522 μb/sr
e.observable("diff_t+l", w=2.0, costhkcm=0.5, qsquared=1.0, epsilon=0.6)         # 0.781
e.observable("diff_t+l", w=2.0, costhkcm=0.5, qsquared=1.0, beam_energy=5.0)     # 0.878
```

### Errors and messages

A wrong call raises `ValueError` with the reason: an unknown observable, a missing or surplus kinematic variable, `epsilon` together
with `beam_energy`, a model or channel that does not exist (the message lists what does). The C++ library itself calls `exit()` on some
bad inputs it does not check; the Python layer validates first, but a damaged model or data file can still end the process with an
`ERROR:` line on stderr. The library also prints `INFO` and `WARNING` lines on stderr (for example "No conversion rules for EM coupling
constants of diagram type X", or "Requested calculation outside the physical plane" for an unphysical point). They are normal; redirect
stderr if they bother you.

## Experimental data

The models were fitted to published measurements, which come with the package:

```python
sc.data.ISOSPIN_CHANNELS                  # (1, 2, 3, 4, 5, 6, 8, 10)
sc.data.catalogue(1)                      # 68 datasets of channel 1: DatasetInfo(id, iso, description)
ds = sc.data.load(1, 134)                 # CLAS 2009 dσ/dΩ for p(γ,K⁺)Λ
```

The channel can be given by name (`sc.data.catalogue(sc.Channel.GP_TO_KPLUS_LAMBDA)`, `sc.data.load("K+Lambda", 134)`), and a dataset by words of its
description instead of its number; the words must select exactly one dataset of the channel:

```python
sc.data.catalogue("K+Lambda", match="saphir 98")        # the datasets whose description contains all the words (case does not matter)
ds = sc.data.load("K+Lambda", "saphir 98 tot")           # the same as sc.data.load(1, 102)
sc.data.catalogue(1, match="clas 09")[0].load()          # DatasetInfo.load() reads the dataset; ds.channel is the Channel
```

`load` with words refuses an ambiguous query and lists the matches: `"clas 09 diff"` is the plain, the forward and the two extra-forward CLAS '09 cross
sections. A word that only one of them has selects it (`"clas 09 forward diff"` is dataset 136). The plain set (134) cannot be singled out by words, because
the others contain all its words: use its number from the catalogue.

A `Dataset` holds parallel arrays over its data points:

| attribute | content |
|---|---|
| `ds.observable` | observable name of each point (`"diffcs"`, `"P"`, ...); `ds.observables` lists the distinct ones |
| `ds.amplitude`, `ds.error` | measured value and total uncertainty |
| `ds.physical` | `True` where the point lies inside the physical region |
| `ds.wlab`, `ds.costhkcm`, `ds.t`, `ds.qsquared`, ... | kinematic columns in GeV and GeV² (also `w`, `wcm`, `s`, `u`, `klab`, `kcm`, `pk`, `pklab`); `ds.kin` is the dict |
| `ds.description`, `ds.file`, `ds.reaction`, `ds.meta` | what it is; the data file; `"photo"`, `"electro"` or `"kaoncapture"`; flags such as `ds_dt` |
| `ds.reference` | the paper, see below |

```python
ds.select("diffcs")                       # a subset by observable ...
ds.select(mask=ds.wlab > 2.0)             # ... and/or by a boolean mask
ds.to_dict(); ds.to_frame()               # plain dict of arrays; a pandas DataFrame (needs pandas)
pred = ds.predict(m)                      # the model at the kinematics of every data point (same differential as published)
ds.chi2(m)                                # χ² of the model against the data: 5195.7 for the 2066 points of this dataset
```

`chi2` is a plain χ² on the published errors; the C++ `ChiSquared` of the original fitting code, with its polarisation weighting, is not
reproduced here (it lives in the separate fitting repository). Some descriptions say "Not for fitting": those sets were not part of the
original fits. Loading a damaged data file raises `ValueError`.

## Plotting

`strangecalc.plot` wraps matplotlib (an optional dependency): the model as a curve and the data as points with error bars on the same
axes, with LaTeX axis labels for every observable.

```python
import matplotlib.pyplot as plt
from strangecalc import plot

fig, ax = plt.subplots()
plot.curve(m, "diffcs", "costhkcm", np.linspace(-0.95, 0.95, 60), wlab=2.169, ax=ax, label="RPR-2011")
plot.data(ds, "costhkcm", observable="diffcs", mask=np.isclose(ds.wlab, 2.169, atol=1e-3), ax=ax, cite=True)
ax.legend()
```

- `plot.curve(model, observable, xvar, x, ax=None, label=None, **fixed)`: `x` are the values of `xvar`; every other variable is fixed by
  keyword. Unphysical points are not drawn.
- `plot.data(dataset, xvar, observable=None, ax=None, label=None, mask=None, cite=False, **style)`: only physical points; `style` goes to
  `errorbar`. `cite=True` adds the journal reference to the legend label.
- The helpers draw one dataset at a time and do not choose datasets for you: pick one and a `mask` that fixes the other variables to
  the value of your curve, as above. `notebooks/validation.ipynb` shows fuller comparisons of the models with the data, a χ² table, and
  redraws figures of the Ghent papers with exactly these helpers.

## Dataset references

Every dataset has a row in `share/data/references.csv` naming the paper it comes from, and `share/data/sources.csv` holds the
papers (authors, title, journal, year, DOI, arXiv id, INSPIRE record), fetched from INSPIRE-HEP by `tools/fetch-sources.py`, so an
arXiv listing carries its published reference. `Dataset.reference` has `arxiv`, `journal`, `doi`, `title`, `authors`, `year`,
`status` and `basis`: `file` = the source is named in the data file, `inferred` = taken from the description (collaboration,
year, reaction), `proposed` or `unknown` = still to be confirmed or identified by the authors. When the paper has a HEPData record,
`hepdata` lists its URL, `hepdata_check` says how the file compares with it (`equal`, `equal-partial`, `equal-converted`,
`approximate` or `differs`; `tools/check-hepdata.py`, details in `DATA_SOURCES.md`) and `hepdata_tables` which tables of the record
hold the dataset (e.g. `ins701097 Tables 7, 9-14`). `sc.data.sources()` lists all
papers; `plot.data(..., cite=True)` puts the journal reference in the legend. Please cite the original measurements when you use their data
(`DATA_SOURCES.md` in the repository lists them), and the model papers (see "Citing" in the main README).

## The original command-line engine

`strangecalc.model.run_cli(arguments)` runs the engine of the old website, `strangeCalculator`, in process and returns its text table; the
argument syntax is described in [docs/command-line.md](https://github.com/wcosyn/strangecalc/blob/main/docs/command-line.md). It is mainly a testing aid (the reference results are
replayed through it); `Model.observable` is the interface to use.

```python
from strangecalc.model import run_cli
print(run_cli("type=photo iso=1 model=rpr-2011 obs=totcs ang-diff=Omega elec-norm=0 energy-var=wlab,1.5,2.0,steps:2"))
```

## Threads and parallelism

The C++ library keeps global and static state, so it is **not thread-safe**. The extension never releases the
GIL, which serialises all calls: threads are safe to use but give no speed-up. To use several cores, use
`multiprocessing` (one process per worker, each with its own library state); a `Model` is created per process.

## Provenance

This package is part of a 2026 revival of the 2014 strangecalc code, carried out by Wim Cosyn with Claude Sonnet 5.5 (an AI
coding assistant from Anthropic) under his supervision. He takes responsibility for the work, including any errors introduced in
the port; the models and data are those of the original authors and collaborations. See "About this port" in the main README.
