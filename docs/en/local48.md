# Adaptive XMC intervals and three year-exclusion regressions

[Reports](README.md) · [Korean edition](../ko/local48.md) · [Frozen plan](validation/LOCAL48_PLAN.md) · [Summary](../../results/local48/summary.csv) · [Individual cells](../../results/local48/diagnosis.csv)

**All three XMC2016 window 11 cells improved on both error measures and width.** Under year exclusion the three-cell mean absolute bias fell by **68.31%**, mean RMSE by **5.71%** and mean width by **9.12%**. The smallest observed coverage among the three was **99.474%**. The intervals still cover the target more often than the nominal 95%.

## Three fixed conditions

Arrows compare the previous scale rule and the local rule on identical fresh allocations. Target, absolute bias, RMSE and width are in percentage points (pp). The coverage column gives the new observed rate.

| Target | Stop | Absolute bias | RMSE | Width | Coverage |
|---:|---:|---:|---:|---:|---:|
| 0.4 | 48 | 0.00374 → 0.00226 | 0.07835 → 0.07382 | 0.45384 → 0.41281 | 99.526% |
| 0.5 | 36 | 0.00473 → 0.00084 | 0.07858 → 0.07390 | 0.45330 → 0.41089 | 99.474% |
| 0.5 | 48 | 0.00178 → 0.00014 | 0.07788 → 0.07369 | 0.45869 → 0.41757 | 99.517% |

Both random streams showed the same direction in all three cells. Pooled simultaneous lower bounds for the absolute bias gains were 0.000532, 0.002899 and 0.000275 pp in table order. We combined normal Monte Carlo margins for both signed means with Bonferroni adjustment over 352 means per scope. At 0.5 pp and 48 boards, each stream alone still had a bound crossing zero. At 0.4 pp and 48 boards the older bridge rule still had less absolute bias (0.00107 pp).

## Paired comparisons

| Method | Group | Mean absolute bias (pp) | Mean RMSE (pp) | Both lower | Both higher |
|---|---|---:|---:|---:|---:|
| local | total | 0.00049 → 0.00039 | 0.08186 → 0.07877 | 123 / 176 | 7 |
| local_year | total | 0.02156 → 0.02097 | 0.08108 → 0.07693 | 104 / 176 | 3 |
| local_year | focus3 | 0.00341 → 0.00108 | 0.07827 → 0.07380 | 3 / 3 | 0 |
| local_year | prior14 | 0.01042 → 0.01016 | 0.07680 → 0.07292 | 8 / 14 | 0 |
| local_year | other11 | 0.01233 → 0.01263 | 0.07640 → 0.07268 | 5 / 11 | 0 |
| local_year | XMC2015 | 0.02721 → 0.02686 | 0.08301 → 0.07892 | 46 / 88 | 3 |
| local_year | XMC2016 | 0.01591 → 0.01509 | 0.07915 → 0.07495 | 58 / 88 | 0 |
| local_window | total | 0.02066 → 0.02016 | 0.07589 → 0.07295 | 92 / 176 | 6 |
| local_window | prior22 | 0.02500 → 0.02377 | 0.07847 → 0.07550 | 14 / 22 | 0 |

The full fit, year exclusion and window exclusion improved mean absolute bias by 21.18%, 2.72% and 2.43% and mean RMSE by 3.77%, 5.11% and 3.87%. Both years improved on average in all three scopes. Small full-fit biases are sensitive to simulation noise. Only six full-fit absolute bias gains had positive simultaneous lower bounds.

- In the original 14 year exclusions, mean absolute bias fell 2.49% and RMSE fell 5.05% versus scale. RMSE improved in all 14. Mean absolute bias **rose 2.49% in the other 11**. Increases affected XMC2016 window 04 at (0.5, 36), (0.4, 48), (0.3, 48), (0.2, overall), (0.2, 48) and window 11 at (0.3, 48). All 11 still improved on both errors against bridge_year. The three joint regressions among all 176 year exclusions occurred in XMC2015 window 02 at 0.5, 0.4 and 0.2 pp.
- In the 22 previous window exclusions both errors remained lower than narrow_window in all 22 on both streams. The corresponding pooled counts versus bridge_window and scale_window were 17 and 14. [Cell results](../../results/local48/diagnosis.csv) give the paired differences and Monte Carlo uncertainty.

## Width and coverage

The uniform control uses the new center with a single recalibrated factor per scope. The adaptive rule uses a reserved-count factor and observed dispersion. The wider share is the equal-cell average of the fraction of allocations with a wider interval than scale. Counts at or above 99% illustrate persistent overcoverage.

| Method | Mean width (pp) | Reduction | Uniform (pp) | Extra reduction vs uniform | Wider share | Cells ≥99% |
|---|---:|---:|---:|---:|---:|---:|
| local | 0.45214 → 0.39971 | 11.60% | 0.42953 | 6.94% | 0.59% | 124 → 104 |
| local_year | 0.42388 → 0.38750 | 8.58% | 0.40693 | 4.77% | 3.74% | 122 → 118 |
| local_window | 0.41258 → 0.37804 | 8.37% | 0.40127 | 5.79% | 14.01% | 141 → 107 |

Each entry below is a minimum over 176 cells. The width-only check keeps the previous center and uses the actual adaptive width, including its dependence on the new estimate. The last column gives the one-sided 95% Bonferroni Wilson lower limit across 176 cells within each scope.

| Method | Previous | New center only | New width only | Uniform | Both changes | Simultaneous |
|---|---:|---:|---:|---:|---:|---:|
| local | 95.292% | 96.366% | 93.997% | 95.331% | 95.334% | 95.287% |
| local_year | 95.362% | 96.515% | 94.442% | 95.638% | 95.445% | 95.399% |
| local_window | 95.367% | 96.192% | 94.593% | 95.524% | 95.481% | 95.434% |

| Method | First stream minimum | Second stream minimum | Min. pooled Wilson lower limit | Mean coverage | Within 94.5–95.5% |
|---|---:|---:|---:|---:|---:|
| local | 95.336% | 95.332% | 95.307% | 99.218% → 98.586% | 5 |
| local_year | 95.443% | 95.439% | 95.419% | 98.926% → 98.826% | 2 |
| local_window | 95.478% | 95.484% | 95.454% | 99.165% → 98.855% | 0 |

Each scope cleared 95% in all 176 cells on each stream, including the six rare cells. All 176 cell-average widths per scope fell. The pooled minima occurred in XMC2016 window 10 at 0.5 pp for the full fit and window 07 at 0.3 pp for both exclusions. Changing width alone missed the floor in 6, 9 and 4 cells. Only 5, 2 and 0 cells passed the stricter proximity check, which requires the entire two-sided 95% Wilson interval within 94.5–95.5%. The shared maximum within each reserved count still protects the difficult cells. Mean coverage remains above 98.5%.

## Measurement cost

On the [matched cost sample](../../results/local48/budget.csv), scale and local used the same records, 160 bit draws per reserved board and a maximum of 48 boards. Mean usage was 33.15 boards for XMC2016 and 32.45 for XMC2015. Relative to fixed46, modeled XMC2016 total cost fell from KRW 1,906,239 to KRW 1,361,929 (28.55%) and incremental cost from KRW 629,831 to KRW 85,521 (86.42%). XMC2015 incremental cycles fell from 1,177.08 to 194.19 (83.50%). Each panel used the first 1,250 allocations per primary batch across three windows and four targets. These are modeled costs.

## Why the three biases increased

The [previous comparison](../../results/local48/historical.csv) moved three already positive biases up by 0.002734, 0.002713 and 0.000253 pp at (0.4, 48), (0.5, 36) and (0.5, 48), respectively. In the last case the simultaneous interval for the increase included zero. All three RMSEs fell because the reduction in variance exceeded the increase in squared bias.

On [historical development draws](../../results/local48/ablation.csv), the intercept, limited signal and pair skew together added 0.09676, 0.09670 and 0.09776 pp. The three frequency terms offset only 0.09405, 0.09405 and 0.09755 pp. A constant 0.003 pp reduction would have cut the three-cell mean absolute bias from 0.00359 to 0.00146 pp in the previous comparison, but increased the 176-cell average from 0.02159 to 0.02195 pp.

The new year rule adds 0.001 pp, adds 0.003 at stop 24 or subtracts 0.004 at stop 36, reduces the weight of the bounded signal from 0.24 to 0.20 and subtracts 0.12 times the average scaled third moment of triple scores. Stop 48 has no extra offset. This uses the observed scores and stop across both panels. The full fit reweights the error penalties on the same 84 terms. For each omitted window, we average a fresh raw 77-term fit excluding that window in both years, the old shared rule and the new shared rule. [Fitting code](../../src/local48_fit.py) and [coefficients](../../src/local48.json) give the exact specifications.

## Where the extra width came from

The previous scope-wide factors had to accommodate XMC2016 window 10. On development allocations, the median across cells of the 95th percentile of absolute error divided by the previous half width was 0.675, 0.729 and 0.714, with maxima near 0.984. In the 0.2 pp year-exclusion cell of window 10, the mean interquartile range across reserved boards was 0.388 pp, rising to 0.464 pp among misses. This supports using measured dispersion for local adjustment.

The [width calculation](../../src/local48_method.py) starts from the bridge half width. It scales it by a multiplier limited to 0.65–1.40 and a [development factor](../../results/local48/calibration.csv) for the training scope and number of reserved boards. The multiplier uses the shift from the board median, the bounded signal and either standard deviation for the full fit or interquartile range for exclusions. The base already includes the observed stop. The rule uses no cell ID or reference error when scoring a measurement.

## Scope and reproduction

[c17e452](https://github.com/Kowntaewook/sram-puf-cli/commit/c17e452338f6651e627593133e7c03a1d892a1ee) fixed the design before the new draws. For each panel, two streams supply 2.4 million ordinary allocations for the three main windows and another 2.4 million for the seven [additional windows](../../results/local48/extra.csv). The 176 cells comprise 24 overall, 24 early, 72 exact stops and 56 additional overall cells. Only the six exact stops at 0.5 pp and 48 boards use [conditional draws](../../results/local48/rare.csv) of 180,000 each. Overall, early and cost estimates use only ordinary allocations. Cells overlap and receive equal weight in reported averages. Invalid intervals count as misses.

The target is the panel mean of all 36 pair scores across nine starts. Bias and RMSE describe the verification center. The original stopping estimate and decision are unchanged. The training scopes are sensitivity checks. We explored both years to choose features, constants and penalties and included both years and all windows in width calibration. Fresh allocations assess repeatability on those panels. Coverage on new devices, years and individual stops of the additional windows remains unknown.

Choose the training scope before measurement. For a future unseen window, the CLI uses the raw 77-term fit on all available development windows before mixing. The replay refits with each assessed window removed. Inspection and single measurements use the Python standard library.

```sh
python3 src/local48.py --group focus3 --method local_year
python3 src/local48.py --group prior22
python3 src/local48.py --group prior14
python3 src/local48.py --group rare
python3 src/local48.py --group total --sample confirm
python3 src/local48.py --view historical --focus
python3 src/local48.py --view diagnosis --method local_year --focus
python3 src/local48.py --view ablation --focus --format csv
python3 src/local48.py --view xmc --method local_window --stop 48
python3 src/local48.py --view extra --method local_year
python3 src/local48.py --view calibration --chip XMC2016_block_10
python3 src/local48.py --view budget
python3 src/local48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/local48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope new-year
```

The replay needs NumPy in the [research environment](../../README.md) and a C++17 compiler. The audit checks the frozen coefficients and width factors against the development allocations.

```sh
python3.12 -B src/local48_audit.py --workers 2
python3.12 -B src/local48_study.py ordinary --workers 2
python3.12 -B src/local48_study.py rare --workers 2
python3.12 -B src/local48_study.py extra --workers 2
python3.12 -B src/local48_report.py
python3.12 -B -m unittest discover -s tests -p test_local48.py
```
