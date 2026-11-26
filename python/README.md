# strangecalc (Python)

Python interface to the Ghent strangecalc kaon and pion photo-/electroproduction models.

```python
import numpy as np, strangecalc as sc
m = sc.Model("rpr-2011", iso=1)
m.observable("diffcs", wlab=1.5, costhkcm=np.linspace(-1, 1, 21))
```

## Threads and parallelism

The C++ library keeps global and static state, so it is **not thread-safe**. The extension never releases the
GIL, which serialises all calls: threads are safe to use but give no speed-up. To use several cores, use
`multiprocessing` (one process per worker, each with its own library state); a `Model` is created per process.

## Dataset references

`Dataset.reference` holds `{"arxiv": ..., "journal": ...}` scraped from the free text of the legacy data file
(about 65 % of the datasets mention one); `plot.data(..., cite=True)` adds it to the legend.
