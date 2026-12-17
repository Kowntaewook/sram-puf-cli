# XMC bias by year and interval calibration

[Reports](README.md) · [Korean edition](../ko/scale48.md) · [Frozen plan](validation/SCALE48_PLAN.md) · [Summary](../../results/scale48/summary.csv) · [Individual cells](../../results/scale48/diagnosis.csv)

**Under year exclusion, mean absolute bias fell by 43.79% and mean RMSE by 5.53% across the earlier 14 cells.** Width fell by 25% at identical measurement cost and a maximum of 48 boards. Both error averages and width also fell under the full fit and boot-window exclusion. Observed coverage and simultaneous lower limits reached 95% in all 176 cells per scope.

## Fresh allocations

The reference is the mean bit disagreement rate over all boards and 36 pairs for each year and window. We kept the point estimate and stopping rule and evaluated the **verification interval center**. Both the absolute value of the signed mean error and RMSE were computed within each cell, then averaged with equal cell weights. Entries compare bridge → scale on matched fresh allocations in pp.

| Scope and group | Mean absolute bias | Mean RMSE | Both better | Both worse |
|---|---:|---:|---:|---:|
| scale_year · prior14 | 0.01870 → 0.01051 | 0.08129 → 0.07679 | 11 / 14 | 0 |
| scale_year · block04 | 0.02864 → 0.01309 | 0.08250 → 0.07622 | 7 / 7 | 0 |
| scale_year · rest7 | 0.00875 → 0.00793 | 0.08009 → 0.07737 | 4 / 7 | 0 |
| scale_year · other162 | 0.02536 → 0.02255 | 0.08580 → 0.08145 | 108 / 162 | 4 |
| scale_year · XMC2015 | 0.02729 → 0.02724 | 0.08686 → 0.08301 | 43 / 88 | 4 |
| scale_year · XMC2016 | 0.02237 → 0.01594 | 0.08403 → 0.07915 | 76 / 88 | 0 |
| scale_window · prior22 | 0.02643 → 0.02500 | 0.08021 → 0.07847 | 17 / 22 | 3 |
| scale · total | 0.00083 → 0.00047 | 0.09258 → 0.08184 | 118 / 176 | 2 |
| scale_year · total | 0.02483 → 0.02159 | 0.08545 → 0.08108 | 119 / 176 | 4 |
| scale_window · total | 0.02212 → 0.02069 | 0.07778 → 0.07588 | 114 / 176 | 15 |

- **Earlier 14 under year exclusion.** On each seed 11 improved on both measures and all 14 improved on RMSE. All seven regressions in window 04 improved on both. Against the earlier narrow_year, the 14 averages fell from 0.01286 to 0.01051 pp and from 0.08389 to 0.07679 pp, reductions of 18.28% and 8.46%. Mean absolute bias in the seven window 04 cells remains above 0.00888 pp for narrow_year.
- **Three increases in absolute bias** occurred in XMC2016 window 11 at 0.5 pp and 36 boards, 0.4 pp and 48 boards, and 0.5 pp and 48 boards. A Bonferroni normal approximation over the 352 signed mean errors for both methods confirms the first two increases. The direction of the last 0.00025 pp change is uncertain. Across the 14, paired Monte Carlo standard errors were at most 0.000053 pp for the bias difference and 0.000015 pp² for the MSE difference.
- **Earlier 22 under window exclusion.** All 22 retained joint improvements against narrow_window on both seeds. Against the immediate predecessor bridge_window, 17 improved on both measures. Both errors increased in XMC2015 window 03 at targets 0.3, 0.4 and 0.5 pp.
- Across 176 year exclusions mean absolute bias fell by 13.06% and mean RMSE by 5.11%. Mean absolute bias fell by 0.18% on XMC2015 and 28.76% on XMC2016. Four joint regressions came from XMC2015 window 04 at 0.5 pp and 36 boards and 0.3, 0.4 and 0.5 pp at 48 boards. Both errors increased in 15 of 176 window exclusions.

## Changing the center and width separately

Coverage entries give minima over 176 cells. All scopes previously averaged 0.56518 pp in width. Narrowing the old intervals alone fell short of 95% at all four targets in XMC2016 window 10 in each scope. Applying both changes cleared the floor in every cell.

| Method | Previous | Center only | Width only | Combined | Mean width (pp) | Width reduction |
|---|---:|---:|---:|---:|---:|---:|
| scale | 96.923% | 98.681% | 91.653% | 95.310% | 0.45214 | 20% |
| scale_year | 99.011% | 99.329% | 93.735% | 95.376% | 0.42388 | 25% |
| scale_window | 99.258% | 99.484% | 93.898% | 95.375% | 0.41258 | 27% |

The minima occurred in XMC2016 window 10 at 0.5 pp for the full fit and 0.2 pp for both exclusions. The table shows seed minima and the minimum pooled two-sided 95% Wilson lower limit and one-sided 95% Bonferroni Wilson lower limit over 176 cells per scope. The mean coverage remains high. Few cells fall inside the original 94.5–95.5% band. These limits quantify Monte Carlo uncertainty for assignments on the same panels.

| Method | First seed | Second seed | Per cell | Simultaneous | Mean coverage | Inside band |
|---|---:|---:|---:|---:|---:|---:|
| scale | 95.323% | 95.296% | 95.283% | 95.262% | 99.640% → 99.221% | 2 / 176 |
| scale_year | 95.373% | 95.379% | 95.349% | 95.329% | 99.795% → 98.921% | 1 / 176 |
| scale_window | 95.385% | 95.364% | 95.348% | 95.328% | 99.933% → 99.161% | 1 / 176 |

## Why absolute bias rose by 44.59% under year exclusion

The [previous experiment](bridge48.md) used one common formula for either omitted year. The [earlier 14](../../results/narrow48/diagnosis.csv) were the cells in which both errors increased on stable. Eight stopped at 48 boards, four at 36, and two were unconditional aggregates. The [historical comparison](../../results/scale48/historical.csv) shows that mean absolute bias rose from 0.01296 to 0.01874 pp under narrow_year → bridge_year.

| Subset of the earlier 14 | Absolute bias | RMSE | Mean shift |
|---|---:|---:|---:|
| Seven in XMC2016 window 04 | 0.00882 → 0.02863 | 0.08221 → 0.08253 | +0.02038 |
| Other seven | 0.01710 → 0.00885 | 0.08565 → 0.08009 | +0.00650 |

- **All seven increases came from window 04.** The previous change added `0.03 − 0.03L − 0.05S` to the center. L is the limited mean–median signal and S averages board-level scaled third moments of pair scores. On development draws for the six exact stops in 04, L contributed +0.00016 pp and S contributed −0.01019 pp. In the other seven cells S contributed −0.02378 pp. In 04 this term offset less of the constant increase and the model overestimated the mean.
- Across the 14, squared bias rose by 0.000286 pp² while error variance fell by 0.000715 pp². Mean RMSE fell from 0.08393 to 0.08131 pp. Lowering the center uniformly by 0.01 pp would reduce mean absolute bias to 0.01542 pp in the 14. In the remaining 162 it would increase absolute bias from 0.02534 to 0.02792 pp and RMSE from 0.08581 to 0.08689 pp.

## Rule and scope

Each reserved board supplies 36 pair scores from nine consecutive starts. P(t) averages the within-board fraction of scores whose absolute deviation from the board mean exceeds t pp. Q(t) uses the absolute [residuals after removing common start effects](bridge48.md). Both directions of year exclusion use the same [fixed formula](../../src/scale48_method.py).

`M + 0.23 + 0.24L − 0.08S − 0.35P(0.05) + 0.60P(0.10) − 0.70Q(0.25)`

M and F are the median and mean of board pair averages. L clips F − M − 0.09 − 0.7R to the range from −0.4 to 0.4. R is the [existing weighted average](../../src/moment48_method.py) of the assigned triple score minus the board pair average. S scales centered scores by the standard deviation of 84 triple scores plus 0.03 before cubing.

- **Full fit** adds Q(t) at 0.05, 0.1, 0.25, 0.5, 1, 2 and 4 pp to the existing 77 terms. The [objective](../../src/scale48_fit.py) adds 0.0005 times mean cell MSE and 0.0000001 times the sum of squared coefficients weighted by feature second moments to the equal-cell mean of squared biases. Coefficient 13 stays at zero.
- **Year exclusion** uses the new fixed rule. **Window exclusion** averages the original 77-term refit excluding the same window in both years (40%) and the new fixed formula (60%). Starting with the unmixed fit avoids applying the fixed component twice.
- Choose `known`, `new-year` or `new-window` from training support before seeing outcomes. The live CLI uses the available full 77-term fit for a previously unseen window. Only the study uses [coefficients refitted with a specific historical window omitted](../../src/scale48.json).

The [development comparison](../../results/scale48/ablation.csv) covers 72 exact stops and 56 additional cells. The unconditional XMC2016 window 04 cell at 0.2 pp is excluded, leaving 13 of the earlier 14. Entries show mean absolute bias / mean RMSE in pp.

| Method | Earlier 13 | All 128 |
|---|---:|---:|
| narrow_year | 0.01378 / 0.08461 | 0.03025 / 0.09200 |
| bridge_year | 0.01822 / 0.08186 | 0.02602 / 0.08598 |
| scale_year | 0.01001 / 0.07732 | 0.02252 / 0.08152 |
| bridge | 0.00120 / 0.09322 | 0.00081 / 0.09288 |
| penalty | 0.00095 / 0.09543 | 0.00064 / 0.09508 |
| scale | 0.00052 / 0.08002 | 0.00044 / 0.08247 |
| bridge_window | 0.01269 / 0.07641 | 0.02370 / 0.07875 |
| equal_mix | 0.00768 / 0.07610 | 0.02241 / 0.07796 |
| scale_window | 0.00776 / 0.07396 | 0.02198 / 0.07665 |

Changing only the penalties increased full-fit RMSE. Including the residual frequencies in scale reduced both metrics. Raising the fixed share from half in equal_mix to 60% reduced both averages over 128 cells but slightly raised mean absolute bias for the 13.

## Why coverage was high

The center uses the 36 pair scores deterministically. The former half width retains the variance from 160 random bit draws per reserved board. This term accounted for an average 94.65% of the underlying variance in 24 primary unconditional cells on [development draws](../../results/scale48/calibration.csv). Removing it entirely would sharply reduce coverage because earlier reductions already scale the half width.

We took the cell-wise 95th percentiles of absolute error of the new center divided by the previous half width. In each scope we rounded the maximum over 176 cells up to a hundredth and added 0.01. Development draws included 100,000 ordinary assignments per year and 18,000 per rare cell. XMC2016 window 10, an additional window, had the largest ratio in every scope.

| Method | Previous maximum | New maximum | Mean coverage without bit variance | Final multiplier |
|---|---:|---:|---:|---:|
| scale | 0.9009 | 0.7867 | 57.68% | 0.80 |
| scale_year | 0.7816 | 0.7382 | 57.38% | 0.75 |
| scale_window | 0.7567 | 0.7177 | 60.57% | 0.73 |

## Cost and reproduction

The [cost model](../../results/scale48/budget.csv) uses the same union of records and 160 bit draws per reserved board for both methods. The maximum was 48 boards. XMC2015 averaged 32.43 and XMC2016 averaged 33.15. Compared with fixed46, XMC2016 incremental cost fell from KRW 631,074 to KRW 86,497 (86.29%) and total cost fell 28.57%. XMC2015 incremental cycles fell from 1,178.43 to 194.50 (83.49%). The cost sample takes the first 1,250 allocations per [primary batch](../../results/scale48/ordinary.csv). The change of seeds affects comparisons with earlier savings. On identical draws, the previous and new rules cost the same.

[0b59a8f](https://github.com/Kowntaewook/sram-puf-cli/commit/0b59a8f8ae852ed3f352b6112637b948682f5135) froze the rules and evaluation. The primary and [additional](../../results/scale48/extra.csv) runs used 2.4 million allocations each per year across two seeds. Among 24 overall, 24 early, 72 exact-stop and 56 additional cells, only the six at 0.5 pp and 48 boards use [conditional samples](../../results/scale48/rare.csv) of 180,000 each. Overall, early and cost summaries use only ordinary draws. Invalid intervals count as misses.

Exploration of both panels and prior splits informed feature selection, constants, mixing and width multipliers. In particular, the shared rule for year exclusion reflects development results from both years. New assignments measure reproducibility and sensitivity within these panels. Coverage on an independent year or new hardware remains unverified.

```sh
python3 src/scale48.py --group prior14
python3 src/scale48.py --group prior22
python3 src/scale48.py --group block04
python3 src/scale48.py --group other162
python3 src/scale48.py --group total --sample confirm
python3 src/scale48.py --view historical --focus
python3 src/scale48.py --view diagnosis --method scale_year --focus
python3 src/scale48.py --view ablation --focus --format csv
python3 src/scale48.py --view xmc --method scale_window --stop 48
python3 src/scale48.py --view extra --method scale_year
python3 src/scale48.py --view calibration --chip XMC2016_block_10
python3 src/scale48.py --view budget
python3 src/scale48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/scale48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope new-year
```

Inspection and live calculations use the Python standard library. Full replay requires NumPy in the [research environment](../../README.md) and a C++17 compiler. The first command checks that development draws reproduce the frozen coefficients and width factors.

```sh
python3.12 -B src/scale48_audit.py --workers 2
python3.12 -B src/scale48_study.py ordinary --workers 2
python3.12 -B src/scale48_study.py rare --workers 2
python3.12 -B src/scale48_study.py extra --workers 2
python3.12 -B src/scale48_report.py
python3.12 -B -m unittest discover -s tests -p test_scale48.py
```
