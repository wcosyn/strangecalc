# Deliberate deviations from the 2014 library

`expected/` holds the output of the original 2014 libStrangecalc. The patches here change it where the 2014 library was
wrong, and `generate_expected.sh` re-applies them after regenerating, so the tests keep pinning everything else.

- `test_iso2+3.patch`: four printed total chi-squared values (6.655e17 -> 6.671e17, +0.24 %). The 2014 importers loop over the
  lines of a data file counted by newline characters, so a trailing blank line made them read one record past the end of the
  file and store the stale values of the previous record as a new data point: `diff.leps.06` had its last point twice, and
  `jlab_e93_018` its last row twice. The importers now stop at the end of the file. Only the fit data is affected (chi-squared
  and plots), never a calculated observable (the 107 reference cases are unchanged). The chi-squared of channels 2+3 changes
  because it is weighted per dataset by the number of points.
