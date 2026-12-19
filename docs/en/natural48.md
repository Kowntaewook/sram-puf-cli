# Natural stopping and bias at 48 chips

[Korean edition](../ko/natural48.md) · [Plan](validation/NATURAL48_PLAN.md) · [Policy](validation/NATURAL48_POLICY.md) · [CLI](../../src/natural48.py) · [Results](../../results/natural48/)

With the stopping rule operating normally, the new correction reduced mean absolute bias by **1.89%** and mean RMSE by **0.83%** relative to guard. Both improved for each of the four targets on average. The gains were uneven. In 48 of 200 natural cells both errors increased, and bias increased when two training compositions were withheld.

## Why the previous correction struggled

The [previous experiment](pool48.md) compared guard with shrink. We fixed the identities of its 146 joint losses among 600 stop-specific cells before drawing new assignments. [Historical errors](../../results/natural48/history.csv) show 142 recurring in both streams and 114 supported by the simultaneous comparisons. In 145 of 146, absolute bias had already increased at the intermediate pool step. Of the summed MSE increase of 0.106233 pp², squared bias contributed 0.087849 (82.7%) and variance contributed 0.018384.

At 48, absolute bias increased in 112 of 200 cells. Mean absolute bias rose from 0.051051 pp with shrink to 0.051558 with pool and 0.051561 with guard. Mean signed bias moved slightly closer to zero (−0.017440 to −0.017328 pp) because opposite errors cancelled. The 0.5 pp target contributed 0.068831 of the net 0.102058 pp increase summed across cells (67.4%). Among the 45 joint losses at 48, 24 estimates were low and 21 were high. A constant upward correction would worsen those 21.

* **48 chips.** All 45 losses had lower variance. The summed reduction of 0.019495 pp² could not offset a squared bias increase of 0.038509 pp². Guard retained 80% of the move toward pool and added a level adjustment. At the 0.5 pp target, all 18 losses underestimated the mean. Mean signed bias moved from −0.064194 pp with shrink to −0.075730 with pool and recovered only to −0.071872 with guard.
* **Earlier stops.** The 0.2 pp target at 24, 0.4 at 36 and 0.5 at 24 accounted for 28, 28 and 22 losses. Variance rose in 74 of those 78 cells. At 0.2 and 24, the adjustment tended to move with the existing error. Variance explained 85% of the MSE increase there and 58% at 0.4 and 36.

Ordinary assignments reached 48 chips **80.87%** of the time on average. Using the [additive decomposition](../../METHODS.md), that stop accounted for 0.069834 of the 0.078653 pp summed increase in absolute bias across natural cells (88.8%). This [allocation](../../results/natural48/attribution.csv) accounts for changes in the sign of bias. It describes the recorded errors without identifying a physical cause.

## What changed

The [new rule](../../src/natural48_external.py) uses each reserved board's full score and only the continuation readings reached by the stop. It has no access to the population mean, board identity, manufacturer, composition label, window label or future readings.

* At 48, correct guard using the observed fractions in [1, 3) and [6, 9) percent and the level of shrink. Add 0.003 pp at the 0.5 pp target.
* At 0.5 pp and 24 or 36, and at 0.4 pp and 36, retain a quarter of the guard move from shrink. Adjust for the middle fraction, scores at least 9% and the level of shrink.
* At 0.2 pp and 24, reverse the guard move from shrink and subtract 0.0015 pp. Four remaining target and stop combinations retain guard.

We chose the coefficients after exploring all 25 existing compositions with historical results and 14,000 ordinary pilot assignments per composition and window. The [frozen policy](../../validation/NATURAL48_POLICY.md) preceded scoring on two fresh assignment streams. The two extra mixtures removed 4/4/4 or 9/10/9 chips from the below-1%, 1–3% and 6–9% bands. They used matching removals across windows 02–10 and 11–19 and had no role in choosing coefficients. All results reuse recorded chips.

## Matched comparisons

Each stream used 50,000 ordinary assignments per composition and window. Within each **natural** cell we combined signed and squared errors across the stops actually reached, then computed the absolute value of the mean signed error and the root mean squared error. We averaged these cell metrics with equal weights. The 200 primary cells cover 25 compositions, two windows and four targets. Five rare stops per composition and window used 3,000 conditional draws per stream for **stop-specific** evaluation only. Changes in costs and natural errors exclude this extra sampling.

All errors and interval widths are in percentage points (pp). The [group means](../../results/natural48/aggregate.csv) compare estimates on the same draws. The final column counts joint decreases, joint increases and identical results. The remaining cells had mixed changes. Subgroups overlap.

| Group | Cells | Absolute bias, guard → natural | RMSE, guard → natural | Both down / up / unchanged |
|---|---:|---:|---:|---:|
| Natural stops | 200 | 0.051882 → 0.050904 | 0.190511 → 0.188924 | 109 / 48 / 0 |
| Stop at 48 | 200 | 0.051477 → 0.050497 | 0.182106 → 0.180964 | 107 / 58 / 0 |
| Stop at 36 | 200 | 0.055505 → 0.055039 | 0.216709 → 0.214974 | 56 / 3 / 100 |
| Stop at 24 | 200 | 0.051279 → 0.051364 | 0.233671 → 0.232381 | 50 / 6 / 100 |
| All prior exact stops | 600 | 0.052754 → 0.052300 | 0.210829 → 0.209440 | 213 / 67 / 200 |
| Historical losses | 146 | 0.071925 → 0.069330 | 0.210907 → 0.208260 | 94 / 18 / 15 |
| Losses at 48 | 45 | 0.075966 → 0.072058 | 0.181729 → 0.179866 | 24 / 17 / 0 |
| Other exact cells | 454 | 0.046588 → 0.046823 | 0.210804 → 0.209819 | 119 / 49 / 185 |
| Earlier 158 | 158 | 0.055883 → 0.059174 | 0.207410 → 0.207369 | 1 / 54 / 52 |
| Pilot compositions, natural | 64 | 0.063040 → 0.063678 | 0.199839 → 0.198614 | 22 / 22 / 0 |
| Other 17, natural | 136 | 0.046631 → 0.044893 | 0.186121 → 0.184364 | 87 / 26 / 0 |
| Without middle20, natural | 192 | 0.051001 → 0.050439 | 0.191481 → 0.190013 | 101 / 48 / 0 |
| New mixtures, natural | 16 | 0.029253 → 0.025054 | 0.180782 → 0.178842 | 15 / 0 / 0 |
| New mixtures, exact | 48 | 0.026308 → 0.023731 | 0.203386 → 0.201689 | 27 / 0 / 16 |

Against shrink, natural stopping reduced mean absolute bias by 1.19% and RMSE by 1.26%. Both metrics improved over both controls in each stream. Versus guard the paired changes were −0.00097837 and −0.00158616 pp. Their [Monte Carlo standard errors](../../results/natural48/uncertainty.csv) were 0.00001342 and 0.00000795 pp. All ten matched block deletions preserved both signs. These errors capture assignment variability on the observed panels only.

The [paired comparisons](../../results/natural48/diagnosis.csv) use normal approximations for signed bias differences, signed bias sums and MSE differences, with Bonferroni adjustment across three contrasts per comparison in 1,728 full comparisons and separately in 960 refit comparisons. In the 200 natural cells, 106 joint gains and 43 losses against guard had simultaneous support. Among the 146 historical losses, 85 gains and 17 losses had support.

### Two different loss counts

* In the fixed historical 146, guard still lost to shrink in 140 cells on fresh assignments. The new rule lost in 43, and in 19 of the other 454. In the 146, absolute bias still exceeded shrink by 2.26% while RMSE fell by 0.50%.
* On the [same fresh assignments](../../results/natural48/transitions.csv), across 600 cells, joint losses against shrink fell from **145 to 62**. Of the original 145 on these assignments, 99 cleared and 46 remained. The new rule introduced 16 losses. Three of the 19 outside the historical set were already losses under guard.

### Which part helped?

| Natural estimates | Absolute bias | RMSE | Both worse than guard |
|---|---:|---:|---:|
| shrink | 0.051517 | 0.191334 | 85 |
| guard | 0.051882 | 0.190511 | — |
| natural | 0.050904 | 0.188924 | 48 |
| offset | 0.051174 | 0.190255 | 83 |
| early | 0.051768 | 0.189827 | 3 |
| late | 0.050993 | 0.189611 | 58 |

The offset adds 0.005 pp at 48 alone. The late adjustment delivered more of the bias reduction and the early adjustment reduced RMSE with fewer joint regressions. Combining them gave the lowest mean errors among these six methods. Absolute bias rose by 0.17% at 24 and 0.50% in the 454 other cells. It rose 5.89% in the earlier set of 158. All 48 natural cells where both errors increased against guard came from seven compositions. Every natural cell in thin_high and upper20 regressed on both metrics. The additional two mixtures improved by 14.36% and 1.07% in natural absolute bias and RMSE.

### Sensitivity to training composition

Gains were concentrated outside the original eight pilot compositions. [Exclusion fits](../../results/natural48/fold_summary.csv) refit only the three underlying slopes. With the evaluation composition omitted, natural absolute bias rose from 0.063141 to 0.063781 pp across 64 cells. With middle20 also omitted it rose from 0.061729 to 0.064029 pp (+3.73%) across 56 cells, while RMSE fell from 0.204519 to 0.203756 pp (−0.37%). The fixed rule had seen historical compositions. Generalization to a new manufacturing lot remains untested.

## Coverage, width and cost

The [XMC replay](../../results/natural48/stops.csv) reuses the unchanged estimator and assignments. The [external replay](../../results/natural48/external_stops.csv) moves the point estimate while retaining the midpoint offset and radius. The table uses pooled empirical coverage and one-sided Wilson lower bounds adjusted across all 3,312 stop-specific cells (global_low_pct). The minima can occur in different cells.

| Panel | Stop | Cells | Minimum coverage | Minimum adjusted bound | Mean width |
|---|---:|---:|---:|---:|---:|
| XMC | 24 | 888 | 95.996% | 95.860% | 0.30291 |
| XMC | 36 | 888 | 95.778% | 95.574% | 0.30803 |
| XMC | 48 | 888 | 95.803% | 95.406% | 0.30995 |
| AuthentiMem | 24 | 216 | 97.083% | 96.032% | 1.24500 |
| AuthentiMem | 36 | 216 | 97.433% | 96.435% | 1.19750 |
| AuthentiMem | 48 | 216 | 97.534% | 97.321% | 1.10000 |

Every cell exceeded 95%. Applying the same adjustment to each stream separately gave a minimum bound of 95.170% on XMC and 95.246% externally. Mean external coverage was 99.17%, so intervals remain conservative. Mean width stayed at 1.18083 pp across external stop-specific cells and 1.12099 pp under the 200 primary natural conditions.

The primary draws averaged 45.0814 distinct boards and 306.2443 reads. The union of reserved and reached boards never exceeded 48. Reusing all 288 [XMC cost rows per method](../../results/pool48/cost.csv) preserves the 30.49% cycle saving on XMC2015 and 28.63% modeled cost saving on XMC2016 relative to fixed46. No additional measurements were required.

## Reproduce

The offline CLI reads the included tables with Python 3.11 or newer. The default view compares eight methods on the 200 primary cells.

```sh
python3 src/natural48.py
python3 src/natural48.py --group 48
python3 src/natural48.py --group loss146
python3 src/natural48.py --view history --group loss146 --stop 48
python3 src/natural48.py --view attribution --format csv
python3 src/natural48.py --view uncertainty --cohort established
python3 src/natural48.py --view transitions --transition new
python3 src/natural48.py --view diagnosis --group loss146 --reference guard --outcome loss
python3 src/natural48.py --view fold_summary --scheme double --change all
python3 src/natural48.py --view external_stops --method natural
python3 src/natural48.py --view stops
python3 src/natural48.py --view budget
python3 src/natural48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/natural48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
```

Regeneration needs the earlier pool48 tables, the local AuthentiMem file, NumPy and SciPy. Use a C++17 compiler or add `--portable` to the mixture command. See the [draw generator](../../src/natural48_draw.py) and [report code](../../src/natural48_report.py).

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/natural48_mixture.py --data raw/authentimem/data.mat --workers 5
python3.12 -B src/natural48_report.py
python3.12 -B -m unittest discover -s tests -p test_natural48.py
```
