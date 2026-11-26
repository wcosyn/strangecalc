# strangecalc (Python)

Python interface to the Ghent strangecalc kaon and pion photo-/electroproduction models.

```python
import numpy as np, strangecalc as sc
m = sc.Model("rpr-2011", iso=1)
m.observable("diffcs", wlab=1.5, costhkcm=np.linspace(-1, 1, 21))
```
