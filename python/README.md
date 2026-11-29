# strangecalc (Python)

Python interface to the Ghent strangecalc kaon and pion photo-/electroproduction models.

```python
import numpy as np, strangecalc as sc
m = sc.Model("rpr-2011", iso=1)
m.observable("diffcs", wlab=1.5, costhkcm=np.linspace(-1, 1, 21))
```

## Provenance

This package is part of a 2026 revival of the 2014 strangecalc code, carried out by Wim Cosyn with Claude Sonnet 5.5 (an AI
coding assistant from Anthropic) under his supervision. He takes responsibility for the work, including any errors introduced in
the port; the models and data are those of the original authors and collaborations. See "About this port" in the main README.

## Threads and parallelism

The C++ library keeps global and static state, so it is **not thread-safe**. The extension never releases the
GIL, which serialises all calls: threads are safe to use but give no speed-up. To use several cores, use
`multiprocessing` (one process per worker, each with its own library state); a `Model` is created per process.

## Dataset references

Every dataset has a row in `share/data/references.csv` naming the paper it comes from, and `share/data/sources.csv` holds the
papers (authors, title, journal, year, DOI, arXiv id, INSPIRE record), fetched from INSPIRE-HEP by `tools/fetch-sources.py`, so an
arXiv listing carries its published reference. `Dataset.reference` has `arxiv`, `journal`, `doi`, `title`, `authors`, `year`,
`status` and `basis`: `file` = the source is named in the data file, `inferred` = taken from the description (collaboration,
year, reaction), `proposed` or `unknown` = still to be confirmed or identified by the authors. `sc.data.sources()` lists all
papers; `plot.data(..., cite=True)` puts the journal reference in the legend.
