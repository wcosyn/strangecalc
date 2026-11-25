# Reference results from the original strangeCalculator

Output of the **original** 2014 binary (`/usr/local/StrangCalc/bin/strangeCalculator`, Debian 7, ROOT 5.34,
libStrangecalc 10.3) taken from the server disk image. Later ports (ROOT 6, CMake, WASM, ...) should reproduce
these numbers.

- `run_reference.sh [IMAGE_MOUNT] [JOBS]` regenerates everything. Needs `bwrap` and `gcc`; no root, no Docker.
- `data/<id>.txt` holds the stdout table, exactly what the website showed in its `<pre>` block.
  `data/<id>.err` holds stderr without ROOT noise (only present when there was something to say).
- `manifest.tsv` gives id, exit code, line count and the exact command-line arguments for every run.
  `SHA256SUMS` covers the `.txt` files.
- Re-running gives bit-identical output (checked), so the hashes are stable.

## Coverage (107 runs, ~1 MB)

Models and channels: rpr-2011 (iso 1), rpr-2007 (iso 1, 2, 3) and VR-2014 (iso 1, 8, 10), plus the pure-background
variants of the RPR models. For each there are:

- photoproduction: σ, dσ/dΩ, all single/double polarization observables, transversity and helicity amplitudes,
  dσ/dt
- electroproduction: all structure functions (with `elec-norm` 0 and 1), induced and transferred polarizations
  with ε, and dσ/dt
- `variants_*`: other kinematic variables (`s`, `W`, `E_cm`, `-u`, step sizes, synchronised lists, `E_e`, single point)

## Quirks of the original binary

- It always **aborts at exit** (`double free or corruption`, rc=134) in the ROOT static destructors, *after* the
  table is written. The manifest therefore shows rc=134 for every run; this is expected and not a failure.
  The abort loses block-buffered stdout, so the script LD_PRELOADs `tools/unbuf.c` (unbuffered stdout).
- Unphysical kinematic points are silently dropped from the table, so row counts vary with the grid.
- stderr has `INFO ... No conversion rules ... diagram type X` for most RPR runs, and an occasional
  `Requested calculation outside the physical plane` warning.

## Not covered yet

The grids are deliberately small. The full matrix takes only about 6 s, so denser grids (and the full angular
range per energy) are cheap to add if the community needs them (see roadmap question 3).
