# Bias, variance and asymmetric intervals after stopping

[Reports](README.md) · [Korean](../ko/margin48.md) · [Design](validation/MARGIN48_PLAN.md) · [External plan](validation/MARGIN48_EXTERNAL.md) · [Methods](../../METHODS.md) · [Tables](../../results/margin48/)

**All 3,120 pooled stop cells covered the reference in at least 95% of assignments with at most 48 chips.** Relative to taper, XMC point estimates stayed fixed and intervals narrowed 2.50%. Across 456 AuthentiMem cells the mean interval narrowed 5.28%, mean absolute bias fell 0.68% and mean RMSE fell 0.53%. Mean coverage moved from 99.44% to 99.06%. Measurement costs stayed the same.

Of the 47 historical losses to joint, 44 recurred on new assignments and 19 remained after correction. Of the eight losses to partial, seven remained. Both errors rose against taper in 35 of 456 cells. These are repeated assignments of the same chips.

## What raised both errors

A cell identifies one composition, record window, target and stopping count. The outcome is a finite-panel mean. Each chip contributes its average mismatch rate across all 36 pairs of nine records. A loss requires strictly higher absolute bias and RMSE. The two groups were fixed from [taper](taper48.md) before evaluation. They do not overlap.

- **47 against joint.** Both historical streams reproduced 42. Variance rose in 43 and contributed 67.41% of the total increase in MSE. The variance of the extra correction added 76.47% and twice its covariance with the previous error offset 9.06%. Squared bias added the remaining 32.59%. Four combinations held 38 losses, all with higher variance. These were 0.5 at 24 or 36 chips and 0.3 or 0.2 at 48. In 12 of the 13 cases at 0.5 and 24 chips the estimate was low. Of the 47, 37 were outside the eight development compositions.
- **Eight against partial.** These came from the prior 11. Seven recurred in both streams and seven had positive bias. At 0.2 and 36 chips, thin_high, upper20 and random20 in records 02–10 accounted for 81.82% of all eight cases' excess MSE. In those same records thin_low had bias −0.2878 percentage points. Lowering every estimate would increase that error. Across the eight, variance contributed 71.91% of excess MSE.

The [historical pairs](../../results/margin48/history_pairs.csv) support both increases in 27 and six cases respectively after accounting for 408 and 11 comparisons together. The decomposition compares errors on the same assignments. It does not identify a physical cause inside the chips.

## Paired results

The estimator limits variance growth in the four high-loss combinations and uses the observed score distribution for the extra correction. It does not receive manufacturer, composition ID or the reference mean. XMC uses the taper point unchanged. The external interval midpoint can lie 0.005 to 0.055 percentage points above the reported point. Only interval coverage uses this shift.

In this table each cell has equal weight. Errors are in percentage points, taper → margin. The last column counts strict improvements and regressions on both metrics. Groups can overlap.

| Group | Mean absolute bias | RMSE | Both down / up |
|---|---:|---:|---:|
| loss47 | 0.041834 → 0.041563 | 0.220173 → 0.218540 | 28 / 1 |
| loss8 | 0.078217 → 0.073832 | 0.234606 → 0.231896 | 5 / 0 |
| prior143 | 0.062707 → 0.060772 | 0.216161 → 0.214912 | 79 / 10 |
| loss13 | 0.053050 → 0.053006 | 0.195133 → 0.194072 | 4 / 2 |
| loss7 | 0.038315 → 0.037690 | 0.191748 → 0.191583 | 4 / 2 |
| loss11 | 0.077062 → 0.072916 | 0.234067 → 0.231912 | 6 / 0 |
| previous (408) | 0.058278 → 0.058004 | 0.216825 → 0.215714 | 178 / 33 |
| extra (48) | 0.040970 → 0.039641 | 0.209996 → 0.208655 | 29 / 2 |
| combined (456) | 0.056456 → 0.056071 | 0.216106 → 0.214971 | 207 / 35 |

Among the 47, margin beat joint on both metrics in 13, lost in 19 and traded one error for another in 15. The eight remain difficult. Mean absolute bias and RMSE on those cells were 0.041269 and 0.198401 with partial. The remaining gap is substantial. Of the 55 flagged cases only thin_low in records 02–10 at 0.2 and 36 chips worsened on both metrics against taper. Its absolute bias rose by 0.00588 and RMSE by 0.00932 percentage points.

The [110 paired comparisons](../../results/margin48/pairs.csv) support both gains against taper in 25 of 47 and three of eight. They support one and zero regressions respectively. We apply normal intervals with a Bonferroni adjustment over three means per comparison, using paired error differences, sums and squared-error differences. The separate [456-cell audit](../../results/margin48/all_pairs.csv) supports 154 gains and 19 losses against taper. Of 35 observed losses, 29 recurred in both streams. These intervals quantify Monte Carlo error only.

## Where gains were lost

Across all 456 cells, losses to joint stayed at 57. There were 34 recoveries and 34 new losses. Losses to partial fell from 26 to 22. In loss7, losses to stable rose from zero to two. Among the 143 prior wins, losses to joint went from zero to one. Both errors increased on average in the older loss25 set. In the held and challenge groups mean absolute bias rose even though mean RMSE fell.

At 36 chips, nine of the 35 new regressions had target 0.2 and ten had target 0.4. All nine at 0.2 had negative bias and increased variance. The latter accounted for 72.67% of the excess MSE there. [Deferring](../../results/margin48/sensitivity.csv) the additional correction at these two stops while retaining the interval change reduced 35 losses to 16. However, mean absolute bias on the previous 408 rose from 0.058278 to 0.058323. This exploratory check uses the same evaluation data. It did not change the frozen estimator.

## Coverage and cost

The table reports minima per stop, with a one-sided Wilson lower bound adjusted over all 3,120 pooled cells. Width is the mean full interval in percentage points. No interval was invalid.

| Panel | Stop | Cells | Observed min | Lower min | Width |
|---|---:|---:|---:|---:|---:|
| XMC | 24 | 888 | 96.03% | 95.89% | 0.30291 |
| XMC | 36 | 888 | 95.71% | 95.50% | 0.30802 |
| XMC | 48 | 888 | 95.80% | 95.41% | 0.30992 |
| AuthentiMem | 24 | 152 | 96.78% | 95.69% | 1.24500 |
| AuthentiMem | 36 | 152 | 96.87% | 96.26% | 1.19750 |
| AuthentiMem | 48 | 152 | 97.53% | 97.22% | 1.10000 |

Mean XMC width fell from 0.31482 to 0.30695 and coverage from 99.26% to 99.13%. External width fell from 1.24667 to 1.18083. Overcoverage above 95% fell from 4.44 to 4.06 percentage points. All 12 historical external minima occurred in thin_low in records 02–10. At 24 chips, all 1,145 misses put the interval below the truth. For the new worst cell, at 0.4 and 24 chips, moving the midpoint upward turned 5,718 hits at the same radius into 5,807 of 6,000. The simultaneous lower bound for this cell was 94.74% in the first stream alone. Observed minima in the two separate external streams were 96.43% and 96.99%.

With the same external point, a separately calibrated symmetric interval averaged 1.24000 and covered 99.42%. Changing the interval alone left both point errors unchanged and yielded 96.40% minimum coverage. Returning to joint in the four variance-sensitive combinations yielded mean absolute bias 0.056643 and RMSE 0.215839. All controls are in the [aggregate table](../../results/margin48/aggregate.csv).

The [288 matched XMC cost rows](../../results/margin48/cost.csv) were identical to taper. Compared with fixed46, XMC2015 used 30.50% fewer cycles and XMC2016 modeled cost fell 28.61%. Natural external stops used 45.07 chips and 306.21 reads on average. The reserved prefix can exceed the stopping count. In the natural pool, mean absolute bias fell from 0.055257 to 0.055233 and RMSE from 0.195588 to 0.194537. For the previous 17 compositions alone, natural absolute bias rose from 0.055605 to 0.055671.

## Scope and reproduction

The [design](../../validation/MARGIN48_PLAN.md) and [external parameters](../../results/margin48/parameters.csv) were frozen before scoring. Each stream used 50,000 ordinary assignments per external window and composition. For five rare stops only, the exact-stop analysis used 3,000 conditional assignments per stream. The ordinary pool kept its own actual stops. Coefficients and widths used separate pilot draws on eight compositions. Historical outcomes guided model development. The other nine previous compositions are replays. The two extra removals are new combinations of the same chips. Coverage on another lot remains untested.

These commands use the standard library.

```sh
python3 src/margin48.py --view aggregate --group loss47
python3 src/margin48.py --view aggregate --group loss8
python3 src/margin48.py --view external_stops --method margin
python3 src/margin48.py --view stops --method margin
python3 src/margin48.py --view history_pairs --group loss47 --format csv
python3 src/margin48.py --view pairs --group loss8 --reference partial
python3 src/margin48.py --view all_pairs --format csv
python3 src/margin48.py --view diagnosis --group loss47 --reference taper
python3 src/margin48.py --view aggregate --cohort combined --group ordinary
python3 src/margin48.py --view aggregate --cohort extra
python3 src/margin48.py --view sensitivity --group previous
python3 src/margin48.py --view budget
python3 src/margin48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/margin48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
python3 src/margin48.py --input examples/center48.json --scope xmc --source XMC2016 --total 143 --target-rmse 0.5 --stop 24
```

Rebuilding uses [dependencies](../../requirements.txt), C++17 and [AuthentiMem data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download). For external scripts, add `--portable` to use the slower NumPy sampler. The fit reproduced on Python 3.12, NumPy 1.26.4 and SciPy 1.13.1. Optimizer results may vary across libraries. The evaluation reads the frozen coefficients.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/margin48_study.py --workers 4
python3.12 -B src/margin48_pilot.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/margin48_mixture.py --data raw/authentimem/data.mat --workers 5
python3.12 -B src/margin48_history.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/margin48_report.py
python3.12 -B -m unittest discover -s tests -p test_margin48.py
```
