Compare two or more sets of low-temperature opacity tables: maps and slices of the difference in log κ for every composition, and a table of the largest and mean differences.

![tests](https://github.com/pritam-singh-61/mesa-opacity-diff/actions/workflows/tests.yml/badge.svg)

Tables are paired by X and Z. Both MESA's `lowT_*.data` files and the layout of the Ferguson et al. (2005) tables are read, and a set may mix the two. I used it in my M.S. thesis to compare the Ferguson et al. (2005) tables with tables from our group's AtOP code and with tables rebuilt for the surface composition of TP-AGB models ([tpagb-lowT-opacity](https://github.com/pritam-singh-61/tpagb-lowT-opacity)).

## Install

```
pip install git+https://github.com/pritam-singh-61/mesa-opacity-diff
```

## Use

```
opacity-diff tables_a tables_b --labels F05,AtOP --out comparison
opacity-diff tables_a tables_b --z 0.02 --x 0.7                 # one composition
opacity-diff tables_a tables_b --grid 19x131                    # cubic interpolation onto 19 log R x 131 log T points
opacity-diff tables_a tables_b --window 3.3 3.7 --no-plots      # only the statistics, in part of the table
opacity-diff f05 f05_nograins atop                              # three sets: every pair, and slices with all three
```

For each composition and each pair of sets the output has:

| file | shows |
|---|---|
| `dlogk_map.png` | log κ(a) − log κ(b) over log R and log T, with the zero contour |
| `relative_map.png` | (κa − κb)/κb, each side of zero scaled to its own extreme |
| `distribution.png` | histogram of the differences |
| `dlogk_along_T.png`, `dlogk_along_R.png` | the difference along log T at fixed log R and along log R at fixed log T |
| `derivative_logT.png`, `derivative_logR.png` | where the difference changes fastest |
| `slices_fixed_R/`, `slices_fixed_T/` | log κ of every set along one axis |

Two of the figures for F05 without grains against AtOP at X = 0.7 and Z = 0.02, from my thesis comparison: the map of the difference (largest |Δ log κ| 1.68 dex, at log T = 2.9 and log R = -4), and log κ of F05, F05 without grains and AtOP at log R = -3.

<img src="docs/dlogk_map.png" width="49%" alt="Map of log kappa(F05, no grains) - log kappa(AtOP)"> <img src="docs/slice_logR-3.png" width="49%" alt="log kappa at log R = -3">

`differences.csv` has one row per composition and pair: the largest |Δ log κ| and where it is, and the mean and median difference. Without `--grid`, the comparison uses the table points that all sets share between log T = 2.9 and 4.2 and log R = −8 and 1.

From Python:

```python
from opacity_diff.cli import compare
stats = compare(['f05', 'atop'], ['F05', 'AtOP'], 'comparison', plots=False)
print(stats.groupby('Z').max_abs_dlogk.max())
```

## Tests

`pytest` runs 3 tests on table sets with a known difference. They run on Linux, macOS and Windows on every push.

MIT licence. Pritam Singh, Wichita State University. Table reading and grid code are in [agbtools](https://github.com/pritam-singh-61/agbtools).
