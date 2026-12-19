# Automatic choice of the final correction

[Reports](README.md) · [Korean](../ko/select48.md) · [Design](validation/SELECT48_PLAN.md) · [Decision freeze](validation/SELECT48_POLICY.md) · [Methods](../../METHODS.md) · [Tables](../../results/select48/)

**An observation-based choice reduced both mean errors on the original 408 external cells.** Against always applying the correction, absolute bias fell 0.26% and RMSE 0.45%. Against deferring at both flagged 36-chip stops the reductions were 0.87% and 0.39%. All 3,168 pooled exact stops reached 95% observed coverage within 48 chips. Measurements and interval widths stayed fixed.

The selector remains experimental. Of 35 earlier losses to taper, 33 recurred on new draws and 20 remained after selection. Both errors rose when we refit the selector while omitting one development composition at a time. All draws reused recorded chips.

## Why deferral raised bias

Each condition fixes the chip composition, nine-record window, target and stopping count. The reference is the mean across all chips of their bit mismatch rates over 36 record pairs. A loss means strictly higher absolute bias and RMSE.

In the [previous study](margin48.md), margin lost to taper in 35 of 456 conditions. Of these, 29 recurred in both streams and 19 had simultaneous statistical support. The [historical decomposition](../../results/select48/history.csv) attributes 50.10% of the excess MSE to squared bias, 26.74% to variance of the last correction and 23.16% to twice its covariance with the taper error.

- At 36 chips, 22 conditions lost. Ten at target 0.4 and nine at 0.2 contributed 79.70% of the 35 cases' excess MSE. All nine at 0.2 underestimated the mean and had increased variance. The correction tended to move with the existing error. Its covariance term accounted for 58.4% of those nine cases' excess MSE.
- Of the remaining losses, 12 stopped at 24 and one at 48 chips. At 24 chips, bias squared more than accounted for the net increase because variance fell in aggregate.
- In the original 408, the two flagged stops affect 68 conditions. Deferral eliminated 18 losses but also 26 wins against taper by making their points identical. It saved 0.06545 percentage points of summed absolute bias in the 18 losses and cost 0.19553 in the other 50. The net increase was 0.13008 divided by 408. Mean absolute bias rose from 0.058004 to 0.058323, above taper's 0.058278.

## Comparing policies on new assignments

The [selector](../../src/select48_external.py) sees the measured scores and the direction and size of the proposed change. It decides whether to use the margin point or the taper point. Both branches keep the margin interval offset and width. Manufacturer, composition name, record window label and panel mean are unavailable to the decision. XMC is unchanged.

The numbers below use the new draws. The reference policies always apply the final step (margin), defer at 0.4 and 36 only (defer40), or defer at 0.4 and 0.2 at 36 (defer). The never control uses the taper point throughout with margin intervals. All errors and widths are in percentage points.

| Cells and policy | Mean absolute bias | Mean RMSE |
|---|---:|---:|
| 408 · taper | 0.057890 | 0.216920 |
| 408 · margin | 0.057586 | 0.215803 |
| 408 · defer40 | 0.057761 | 0.215727 |
| 408 · defer | 0.057940 | 0.215674 |
| 408 · select | **0.057436** | **0.214823** |

Each cell has equal weight. The next table compares margin → select. The last column counts cells improving or worsening on both metrics. Groups overlap.

| Group | Mean absolute bias | Mean RMSE | Both down / up |
|---|---:|---:|---:|
| loss35 | 0.088701 → 0.088053 | 0.225593 → 0.224020 | 21 / 1 |
| prior207 | 0.053537 → 0.053601 | 0.212457 → 0.211588 | 101 / 23 |
| previous (408) | 0.057586 → 0.057436 | 0.215803 → 0.214823 | 198 / 42 |
| established (456) | 0.055705 → 0.055485 | 0.215051 → 0.214039 | 228 / 45 |
| additional (48) | 0.038020 → 0.037542 | 0.208909 → 0.207749 | 29 / 4 |
| combined (504) | 0.054021 → 0.053776 | 0.214466 → 0.213440 | 257 / 49 |

In the two separate streams both mean errors fell on the 35, 408, 456 and additional 48. The [paired analysis](../../results/select48/pairs.csv) uses three moments for each of 1,512 contrasts. The simultaneous intervals support 202 gains and 15 regressions against margin in the 504, including 18 gains and zero regressions in the fixed 35. These quantify uncertainty due to random assignments.

Across 504, losses to taper fell from 39 to 24. Five were new losses. Deferring in both 36-chip combinations left 19 but had higher mean errors than select. In the prior 207 there were no losses to taper, though mean absolute bias rose against margin. Among the 456 established cells, mean absolute bias at the 24-chip stop rose from 0.052979 to 0.053180 across 152 cells. Mean absolute bias and RMSE improved at 36 and 48. Losses to joint fell from 66 to 33 across 504, while losses to partial rose from 25 to 27.

## Why nine losses remain

In the [flagged 36-chip cells](../../results/select48/breakdown.csv), losses against taper at 0.4 fell from nine to three out of ten. At 0.2 all nine remained. The selector applied 90.19% of the proposed corrections there. It chose the closer point in 43.79% of draws versus 62.23% for always deferring. The sum of twice the covariances remained positive at 0.01163 squared percentage points. Mean absolute bias was 0.098235 versus 0.093282 under taper. These nine came from conditional draws. None of the 42 ordinary panels stopped at 36 for target 0.2.

Across all 504, the [mean application rate](../../results/select48/selection.csv) was 67.59%. The closer point was selected in 65.52% of draws on average, compared with 54.04% for always applying. In ordinary draws the corresponding choice accuracy was 73.14%. Choosing the closer point more often need not reduce the signed bias of a whole cell.

## Coverage, expense and omitted compositions

Minima are across pooled cells by stopping count. Lower limits are one-sided Wilson bounds adjusted over 3,168 cells. No intervals were invalid.

| Panel | Stop | Cells | Observed min | Lower min | Mean width |
|---|---:|---:|---:|---:|---:|
| XMC | 24 | 888 | 96.03% | 95.90% | 0.30292 |
| XMC | 36 | 888 | 95.75% | 95.54% | 0.30803 |
| XMC | 48 | 888 | 95.81% | 95.53% | 0.30993 |
| AuthentiMem | 24 | 168 | 97.28% | 96.26% | 1.24500 |
| AuthentiMem | 36 | 168 | 96.91% | 96.30% | 1.19750 |
| AuthentiMem | 48 | 168 | 97.47% | 97.23% | 1.10000 |

The external interval width averaged 1.18083 versus 1.24667 for taper. Coverage averaged 99.10% versus 99.08% for margin. The [288 matched XMC cost rows](../../results/select48/cost.csv) equal margin. Compared with fixed46, XMC2015 used 30.46% fewer cycles and XMC2016 modeled costs fell 28.68%. The external ordinary pool averaged 45.08 chips and 306.24 reads. Mean absolute bias fell from 0.054091 to 0.053769 and mean RMSE from 0.194274 to 0.193153 there.

**Generalization remains uncertain.** An additional [eight-fold check](../../results/select48/folds.csv) left both windows of one development composition out of fitting and threshold selection at a time. Earlier point models and widths stayed frozen. Across the 192 held-out cells, mean absolute bias rose from 0.071938 to 0.073200 and mean RMSE from 0.221976 to 0.222132. Both increased for thin_low, thin_high, middle20 and upper20. Minimum observed coverage was 96.96%. Only the final selector was refitted. This diagnostic cannot establish performance on new hardware.

## Reproduction

Each stream uses 50,000 ordinary assignments per external window and composition. Five rare stops use 3,000 independent conditional assignments per stream for exact stops only. Two new removal patterns give 48 additional cells. They reuse the same chips. The [frozen coefficients](../../results/select48/parameters.csv) were selected with both pilot draws before scoring. The eight development compositions and past loss flags informed training.

Use Python 3.11 or newer from the repository root. These commands work offline with the standard library. The source population must contain at least 97 chips for this design. At most 48 are measured.

```sh
python3 src/select48.py --view aggregate --group loss35
python3 src/select48.py --view aggregate --cohort previous
python3 src/select48.py --view breakdown --group loss35 --reference taper --stop 36
python3 src/select48.py --view external_stops --method select
python3 src/select48.py --view stops --method select
python3 src/select48.py --view history --group loss35 --format csv
python3 src/select48.py --view aggregate --cohort established
python3 src/select48.py --view aggregate --cohort additional
python3 src/select48.py --view selection --cohort combined --group ordinary
python3 src/select48.py --view decisions --change thin_low --stop 36 --target-rmse 0.2
python3 src/select48.py --view pairs --reference margin --format csv
python3 src/select48.py --view folds --method select --format csv
python3 src/select48.py --view budget
python3 src/select48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/select48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
python3 src/select48.py --input examples/center48.json --scope xmc --source XMC2016 --total 143 --target-rmse 0.5 --stop 24
```

For full regeneration install [dependencies](../../requirements.txt) and provide [AuthentiMem data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download). XMC requires C++17. The external programs accept `--portable` for slower NumPy sampling. Pilot coefficients reproduced under Python 3.12 with NumPy 1.26.4 and SciPy 1.13.1. Library versions may affect optimization.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/select48_study.py --workers 3
python3.12 -B src/select48_pilot.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/select48_mixture.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/select48_folds.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/select48_report.py
python3.12 -B -m unittest discover -s tests -p test_select48.py
```
