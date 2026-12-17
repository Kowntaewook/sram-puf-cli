# Narrower XMC intervals after stopping

[Experiments](README.md) · [Korean edition](../ko/narrow48.md) · [Frozen plan](validation/NARROW48_PLAN.md) · [Summary](../../results/narrow48/summary.csv) · [Cell diagnostics](../../results/narrow48/diagnosis.csv)

**At the same acquisition cost and a maximum of 48 boards, interval width fell 45% on matched allocations.** With the full fit, mean absolute bias fell 80.72% and mean RMSE fell 27.69% across 176 cells. RMSE fell in all 176 and both errors fell in 160. Observed coverage reached at least 95% in every cell under the full fit and both exclusion checks.

## Results on new allocations

We evaluate the verification interval center, keeping the original point estimate and stopping decisions. The reference is the mean bit mismatch rate across every board in a year and all 36 pairs of the nine consecutive starts. Each cell contributes the absolute value of its signed mean error and its RMSE, averaged separately with equal weights. Units are pp.

| Matched comparison | All 176 absolute bias | All 176 RMSE | Prior 14 absolute bias | Prior 14 RMSE |
|---|---:|---:|---:|---:|
| stable → narrow | 0.00534 → 0.00103 | 0.13219 → 0.09559 | 0.00534 → 0.00130 | 0.12877 → 0.09438 |
| stable_year → narrow_year | 0.03565 → 0.02919 | 0.09478 → 0.09159 | 0.01547 → 0.01293 | 0.08591 → 0.08398 |
| stable_window → narrow_window | 0.03547 → 0.02878 | 0.14102 → 0.09963 | 0.08549 → 0.01577 | 0.17868 → 0.10280 |

- **Prior 14 regressions.** Mean absolute bias fell 75.72% and mean RMSE fell 26.70%. Both fell in 14 cells in the first seed, 13 in the confirmation seed and 13 pooled. Under year exclusion 8 improved on both metrics. Under window exclusion all 14 did.
- **One exception.** In XMC2016 window 04 at 0.5 pp and 48 boards, RMSE fell from 0.11871 to 0.08994 pp while absolute bias rose from 0.001510 to 0.001536 pp. Both signed biases were negative. The increase of 0.000026 pp was smaller than the paired Monte Carlo standard error of the mean error difference, 0.000235 pp. The direction changed across seeds.
- **Other 162 cells.** Both metrics fell in 147. In the previous 22 and the 72 exact stops, the counts were 19 and 61 respectively. Absolute bias rose in 16 of 176. Simultaneous Bonferroni normal bounds for the 352 signed means support 141 decreases and 6 increases, leaving 29 unresolved. They support 12 decreases among the fixed 14.
- **Holdout gap.** The increase in mean absolute bias relative to a full fit fell from 0.03031 to 0.02816 pp for year exclusion and from 0.03013 to 0.02775 pp for window exclusion. Window exclusion increased mean absolute bias in XMC2015 from 0.03424 to 0.03986 pp and in the previous 22 from 0.03685 to 0.04359 pp. It lowered RMSE in 175 cells, with the sole increase in XMC2015 window 08 at 0.5 pp and 48 boards.

## Why both metrics rose in 14 cells

Before the new replay, we fixed the 14 cells where stable had increased both absolute bias and RMSE over joint in the [previous study](stable48.md). Both historical seeds identified the same set. Seven were in XMC2016 window 04, four in its window 11, two in XMC2015 window 11 and one in its window 05. Eight were 48-board stops, four were 36-board stops and two were overall aggregates. Conservative simultaneous bounds supported an absolute bias increase in 10.

1. **Full-fit corrections varied too much across allocations.** The [14-cell decomposition](../../results/narrow48/historical.csv) shows mean absolute bias rising from 0.00158 to 0.00524 pp and mean RMSE from 0.11801 to 0.12878 pp. Variance contributed 0.002707 pp² (98.9%) of the 0.002737 pp² MSE increase. For original error e and center movement d, the increase equals E[d²] + 2E[ed]. Movement partly offset the old error, but the cross term of −0.002947 was smaller in magnitude than mean squared movement of 0.005684.
2. **Window exclusion exposed bias.** On these 14, the historical window exclusions raised MSE by 0.006829 pp² and squared bias by 0.006913 pp². Variance decreased slightly. The causes differed across the two comparisons.
3. **A fixed blend helped locally.** On the historical paired draws, mixing 75% stable with 25% joint reduced both errors in all 14 but increased average absolute bias across 176 from 0.00531 to 0.00592 pp.

## Separating the effects

The [development controls](../../results/narrow48/ablation.csv) cover the 72 exact stops and 56 additional cells. The 0.2 pp overall aggregate in XMC2016 window 04 did not enter training, leaving 13 prior regressions. All rows use the same development draws for evaluation. Only the final row uses 180,000 conditional training draws per rare cell. The others use 45,000. Entries show mean absolute bias / mean RMSE in pp.

| Method | Prior 13 | Training cells, 128 |
|---|---:|---:|
| joint | 0.00139 / 0.11853 | 0.01059 / 0.13767 |
| reweight | 0.00242 / 0.24111 | 0.00287 / 0.29563 |
| penalty | 0.00443 / 0.14871 | 0.00865 / 0.16378 |
| drop13 | 0.00449 / 0.14907 | 0.00838 / 0.16489 |
| hinges | 0.00369 / 0.14183 | 0.00758 / 0.15999 |
| stable | 0.00547 / 0.12980 | 0.00580 / 0.13265 |
| loss | 0.00214 / 0.13165 | 0.00202 / 0.13738 |
| moments | 0.00188 / 0.11071 | 0.00178 / 0.12253 |
| tails | 0.00138 / 0.10833 | 0.00112 / 0.10760 |
| shape45 | 0.00117 / 0.09598 | 0.00102 / 0.09594 |
| narrow | 0.00121 / 0.09599 | 0.00102 / 0.09589 |

Starting with joint, reweight set the ratio of exact-stop to additional weights to 2 to 1 while preserving the total. This reduced average absolute bias across 128 but sharply raised RMSE. The next steps applied the previous penalties (penalty), removed term 13 (drop13), added positive parts of standard deviations above thresholds (hinges) and added board-level interactions (stable). The final step lowered RMSE and increased absolute bias in the 13.

The [new fit](../../src/narrow48_fit.py) retains these relative weights. It minimizes weighted mean squared cell bias plus 0.001 times per-allocation MSE and 0.0000004 times the sum of squared coefficients scaled by feature second moments. This change alone (loss) failed to lower RMSE. The [new summaries](../../src/narrow48_method.py) center 36 pair scores and 84 triple scores at the board mean and divide by the triple standard deviation plus 0.03. The moments row adds four third and fourth moments of these scaled scores. The tails row instead adds the fractions of absolute pair deviations above 0.05, 0.1, 0.25, 0.5, 1, 2 and 4 pp. Combining both sets (shape45) reduced both errors. Increasing the training count had little effect and slightly raised mean absolute bias on development draws.

With one year left, we add 0.02 minus 0.05 times the reserved boards' average scaled third pair moment to the existing fallback. Both directions use the same formula. Window exclusions refit after removing that window from both years. The live CLI uses the full [coefficient vector](../../src/narrow48.json).

## Width and cost

For each of 128 [development cells](../../results/narrow48/calibration.csv) we examined the 95th percentile of absolute error divided by the previous half-width. Using 60,000 ordinary draws per year and 9,000 per rare cell, the maxima were 0.477 for the full fit, 0.494 for year exclusion and 0.533 for window exclusion. We selected a common factor of 0.55 before the new allocations. Mean width fell from 1.02760 to 0.56518 pp. Both panels and their splits informed the rule and width. These are sensitivity checks on new allocations of the same populations. Coverage on independent years or devices remains untested.

Each entry is a minimum over 176 cells. Lower limits use the pooled two-sided 95% Wilson interval per cell and a one-sided 95% Bonferroni Wilson bound across 176 per method.

| Method | First seed | Confirmation | Pooled | Per-cell lower | Simultaneous lower |
|---|---:|---:|---:|---:|---:|
| narrow | 97.582% | 97.562% | 97.572% | 97.552% | 97.537% |
| narrow_year | 97.564% | 97.550% | 97.557% | 97.537% | 97.522% |
| narrow_window | 95.735% | 95.732% | 95.733% | 95.708% | 95.688% |

Minimum coverage occurred under window exclusion in XMC2016 window 10 at 0.2 pp. All three methods exceeded the upper tolerance, passing 0/176 under the earlier two-sided 94.5–95.5% test. The [cost model](../../results/narrow48/budget.csv) keeps the same union of required records and 160 bit draws per reserved board. Relative to fixed46, XMC2016 additional cost fell 86.46% from KRW 628,042 to KRW 85,015 and total cost fell 28.49%. XMC2015 additional cycles fell 83.50% from 1,180.07 to 194.68.

## Reproduction

[Commit 7d0e5cb](https://github.com/Kowntaewook/sram-puf-cli/commit/7d0e5cb3afb781d593a404e87cc329ba99792106) fixed the coefficients, width, allocation and scoring rules. The [main](../../results/narrow48/ordinary.csv) and [additional](../../results/narrow48/extra.csv) windows each use 2.4 million draws per year across two seeds. Of the 24 overall, 24 early, 72 exact and 56 additional cells, only the six 0.5 pp / 48-board cells use [conditional samples](../../results/narrow48/rare.csv) of 180,000 each. Overall, early and cost results use ordinary allocations only. Costs use the first 1,250 allocations in each main batch.

```sh
python3 src/narrow48.py --group total
python3 src/narrow48.py --group focus14 --sample confirm
python3 src/narrow48.py --group other162
python3 src/narrow48.py --group stops
python3 src/narrow48.py --view historical --focus
python3 src/narrow48.py --view diagnosis --focus
python3 src/narrow48.py --view ablation --focus --format csv
python3 src/narrow48.py --view calibration --chip XMC2016_block_10
python3 src/narrow48.py --view xmc --method narrow_window --stop 48
python3 src/narrow48.py --view extra --method narrow_year
python3 src/narrow48.py --view ordinary --method narrow --stop 48 --target-rmse 0.5
python3 src/narrow48.py --view budget
python3 src/narrow48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/narrow48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24
```

Use the [research environment](../../README.md) and a C++17 compiler. The first command regenerates development allocations, checks coefficients and writes the controls and width calibration tables.

```sh
python3.12 -B src/narrow48_audit.py --workers 2
python3.12 -B src/narrow48_study.py ordinary --workers 2
python3.12 -B src/narrow48_study.py rare --workers 2
python3.12 -B src/narrow48_study.py extra --workers 2
python3.12 -B src/narrow48_report.py
python3.12 -B -m unittest discover -s tests -p test_narrow48.py
```
