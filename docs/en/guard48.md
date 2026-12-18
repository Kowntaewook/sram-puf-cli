# XMC bias weighting and interval calibration by target

[Reports](README.md) · [Korean edition](../ko/guard48.md) · [Frozen plan](validation/GUARD48_PLAN.md) · [Summary](../../results/guard48/summary.csv) · [Individual comparisons](../../results/guard48/diagnosis.csv)

**The shared year rule reduced mean absolute bias by 64.43%, RMSE by 21.38% and interval width by 25.90% versus trim_year.** Mean observed coverage fell from 98.496% to 97.187%. The lowest pooled cell reached 95.229%. The measurement plan and its 48-board limit were unchanged. These results apply to new assignments on the same two panels. A separate center refit omitting the evaluated year performed poorly.

## Targeted comparison on fresh allocations

Arrows run from trim to guard on the same assignments. All error and width figures are in percentage points (pp). Coverage is the minimum observed in the indicated group. The 2015 / 02 row is the overall result at 0.2 pp. It is separate from the original 22.

| Method | Group | Absolute bias | RMSE | Width | Coverage |
|---|---|---:|---:|---:|---:|
| guard | window02 | 0.00015 → 0.00010 | 0.06117 → 0.05781 | 0.33301 → 0.33229 | 97.662% |
| guard_year | window02 | 0.07962 → 0.02133 | 0.09589 → 0.05322 | 0.37128 → 0.23752 | 97.406% |
| guard_year | prior22 | 0.02231 → 0.00956 | 0.07136 → 0.05740 | 0.33344 → 0.25614 | 95.229% |
| guard_window | window02 | 0.07111 → 0.04780 | 0.08947 → 0.06843 | 0.35664 → 0.30024 | 97.443% |

In window 02 the shared rule cut absolute bias by 73.21%, RMSE by 44.50% and width by 36.03%. Previously all 51,348 misses in 1,200,000 assignments were overestimates. The new rule had 27,736 misses on that side and 3,398 on the other. Both errors also fell below local_year and local_window in their corresponding comparisons.

For the 22 shared-rule cells, mean absolute bias, RMSE and width fell by 57.14%, 19.56% and 23.18%. All 22 improved on both errors against local_year, the baseline for the earlier 21.38% bias increase. Against trim_year, RMSE fell in all 22 and absolute bias in 21. At 0.4 pp in XMC2015 window 09 the signed bias crossed zero from +0.000109 to −0.000465 pp and RMSE fell 0.010886 pp. The simultaneous Monte Carlo interval for its absolute bias reduction spans zero (−0.000819 to +0.000106 pp).

## Which improvements persisted

Average the absolute value of each cell's mean signed error and the individual cell RMSEs with equal cell weights. The last columns count cells where both errors fell or both rose versus the preceding trim method. Several groups overlap.

| Method | Group | Absolute bias | RMSE | Both lower | Both higher |
|---|---|---:|---:|---:|---:|
| guard | prior22 | 0.00037 → 0.00024 | 0.08313 → 0.07354 | 14 / 22 | 0 |
| guard | total | 0.00035 → 0.00021 | 0.07623 → 0.06972 | 106 / 176 | 4 |
| guard | rare | 0.00032 → 0.00015 | 0.08380 → 0.07591 | 3 / 6 | 0 |
| guard_year | prior22 | 0.02231 → 0.00956 | 0.07136 → 0.05740 | 21 / 22 | 0 |
| guard_year | total | 0.01946 → 0.00692 | 0.06835 → 0.05373 | 169 / 176 | 0 |
| guard_year | focus6 | 0.00835 → 0.00265 | 0.06253 → 0.04760 | 6 / 6 | 0 |
| guard_year | focus3 | 0.00090 → 0.00051 | 0.06744 → 0.05255 | 3 / 3 | 0 |
| guard_year | prior14 | 0.00594 → 0.00132 | 0.06495 → 0.05172 | 13 / 14 | 0 |
| guard_year | other8 | 0.00414 → 0.00033 | 0.06676 → 0.05481 | 7 / 8 | 0 |
| guard_year | rare | 0.00950 → 0.00469 | 0.07253 → 0.05930 | 5 / 6 | 0 |
| guard_year | XMC2015 | 0.02624 → 0.00971 | 0.07114 → 0.05664 | 85 / 88 | 0 |
| guard_year | XMC2016 | 0.01268 → 0.00413 | 0.06555 → 0.05082 | 84 / 88 | 0 |
| guard_window | prior22 | 0.02239 → 0.01801 | 0.07218 → 0.06432 | 16 / 22 | 0 |
| guard_window | total | 0.01964 → 0.01462 | 0.06941 → 0.06096 | 158 / 176 | 0 |
| guard_window | rare | 0.00738 → 0.00281 | 0.07038 → 0.06229 | 5 / 6 | 0 |

Under the shared rule, RMSE fell in every cell. The seven increases in absolute bias were all below 0.00039 pp and none excluded zero under simultaneous Monte Carlo intervals. Positive simultaneous lower bounds supported 158 absolute bias gains and all 176 MSE gains. The bounds use normal approximations, separately correcting for 352 signed means and 176 paired MSE changes within each scope. All six recent regressions and the earlier three improved on both errors. All 14 beat scale_year on both errors. The window blend retained all 22 joint gains over narrow_window.

The full fit had four joint regressions versus trim, at XMC2016 window 04 (0.2 pp overall and 36 boards) and window 06 (0.2 and 0.3 pp overall). Only five full-fit bias gains had positive simultaneous lower bounds. On the six previous year regressions, the full fit's mean RMSE rose 1.17%, while the shared rule's fell 23.88%.

## Width and overcoverage

The rescaled control applies the same calibration procedure to trim widths with the new centers. Extra reduction is relative to this control. Wider share averages the within-cell fraction of individual intervals wider than trim.

| Method | Mean width | Reduction | Rescaled | Extra reduction | Wider share | Cells ≥99% |
|---|---:|---:|---:|---:|---:|---:|
| guard | 0.35455 → 0.31355 | 11.56% | 0.32521 | 3.59% | 25.37% | 33 → 0 |
| guard_year | 0.33343 → 0.24707 | 25.90% | 0.26895 | 8.14% | 8.14% | 61 → 2 |
| guard_window | 0.33983 → 0.27396 | 19.38% | 0.28954 | 5.38% | 6.46% | 72 → 2 |

Mean width fell in 164, 175 and 174 cells for the full, shared and window fits. The one wider shared cell was XMC2015 window 04 at 0.5 pp and 48 boards, from 0.34078 to 0.38837 pp. The reduction in mean excess coverage above 95% was 26.98%, 37.42% and 36.61%, respectively. Applying the new widths alone to the old shared center left 161 cells below 95%. Deploy the matching center and width together.

Each entry below is the minimum across 176 cells. Center only uses the previous widths, width only uses the previous centers. Simultaneous is the one-sided 95% Bonferroni Wilson lower bound within the scope.

| Method | Previous | Center only | Width only | Rescaled | Both | Simultaneous |
|---|---:|---:|---:|---:|---:|---:|
| guard | 95.325% | 95.552% | 91.169% | 95.188% | 95.188% | 95.121% |
| guard_year | 95.552% | 97.852% | 75.963% | 95.154% | 95.229% | 95.161% |
| guard_window | 95.455% | 97.838% | 90.082% | 95.308% | 95.284% | 95.144% |

| Method | First minimum | Second minimum | Min. pooled Wilson lower bound | Mean coverage | Entire Wilson interval within 94.5–95.5% |
|---|---:|---:|---:|---:|---:|
| guard | 95.175% | 95.202% | 95.150% | 98.166% → 97.312% | 4 |
| guard_year | 95.233% | 95.225% | 95.191% | 98.496% → 97.187% | 2 |
| guard_window | 95.266% | 95.188% | 95.220% | 98.553% → 97.252% | 4 |

All 176 cells per scope reached 95% observed coverage in both streams. The lowest pooled coverage for all three scopes occurred in XMC2016 window 07 at 0.3 pp overall. The minimum pooled simultaneous bound exceeded 95% in every scope. One stream-specific bound fell short. At XMC2015 window 08, 0.5 pp and 48 boards, the second window-blend stream covered 85,669 of 90,000 (95.188%). Its simultaneous lower bound was 94.936%. Pooled, 171,574 of 180,000 covered (95.319%), with a 95.144% simultaneous lower bound. Few cells met the stricter proximity test. Substantial overcoverage remains.

## Measurement budget and evaluation design

The [matched cost rows](../../results/guard48/cost.csv) are identical for guard and trim, including the peak of 48 boards. Each reserved board retains 160 bit draws. Using the first 1,250 assignments per primary batch, average usage was 33.15 boards on XMC2016 and 32.47 on XMC2015. Against fixed46, modeled XMC2016 total cost fell from KRW 1,906,222 to KRW 1,361,816 (28.56%) and incremental cost from KRW 630,457 to KRW 86,051 (86.35%). On XMC2015 incremental cycles fell from 1,175.31 to 193.72 (83.52%). The primary estimate and stopping procedure are unchanged. The errors reported here describe the verification center.

The [frozen study](../../src/guard48_study.py) at 6ef25ec used two streams per panel, each with six batches of 100,000 main draws and six additional batches of the same size. Each scope has 24 overall, 24 early, 72 exact-stop and 56 additional overall cells. Of the 72, only the six at 0.5 pp and 48 boards use [conditional sampling](../../results/guard48/proposals.csv) with 90,000 accepted draws per stream per cell. Overall and early rows and costs use only ordinary draws. The same physical boards recur. Extra windows are assessed overall only. Paired comparisons reuse allocations across methods.

## Why the previous method regressed

The [paired history](../../results/guard48/historical.csv) compares local to trim at c8d4f58. For XMC2015 window 02 at 0.2 pp, the shared rule raised an existing overestimate from +0.075168 to +0.079584 pp. Squared bias rose 0.00068334 pp² while variance fell 0.00059669 pp². The remaining increase in mean squared error took RMSE from 0.095398 to 0.095851 pp. With window exclusion the blend moved 40% of the way from local_window to trim_year. Of the +0.005667 pp shift, +0.003900 came from the earlier difference between local_year and local_window and +0.001766 from changing the shared formula.

The [development decomposition](../../results/guard48/ablation.csv) uses 200,000 other assignments for this window. The 108,224 (54.11%) that stopped at 24 boards accounted for 95.33% of the net signed increase. Their mean estimate rose 0.007779 pp, compared with −0.000663 and +0.000730 at 36 and 48 boards. Schedule includes the intercept, target and stop terms. Signal denotes the clipped difference of board mean and median adjusted for the assigned triple. Entries are signed changes in pp.

| Year / window | Schedule | Spread | Signal | Profile | Tails | Clipped deviations |
|---|---:|---:|---:|---:|---:|---:|
| 2015 / 02 · 0.2 | +0.009183 | −0.006179 | +0.009073 | −0.001776 | −0.029916 | +0.024030 |
| 2016 / 07 | +0.003937 | −0.008377 | −0.006674 | +0.007467 | −0.031008 | +0.027185 |
| 2015 / 10 | +0.004565 | −0.011025 | +0.002289 | +0.004802 | −0.029924 | +0.023384 |
| 2015 / 03 | +0.005111 | −0.005313 | +0.002225 | +0.005517 | −0.031059 | +0.030198 |

In the original 22, mean absolute bias rose from 0.018375 to 0.022304 pp (+21.38%). The increase held in 19 cells, each with a positive simultaneous lower bound. RMSE fell in all 22, from 0.077337 to 0.071382 pp on average. Three windows across four targets each contributed 88.74% of the net bias increase. In 2016 / 07 the negative signal and spread deepened an underestimate. In 2015 / 10 the spread and net tail changes did the same. In 2015 / 03 the schedule and profile pushed the mean upward from near zero. This explains estimator behavior. The physical cause is unknown.

### Development controls and transfer risk

Each pair is mean absolute bias / mean RMSE in pp. The 22 include 21 additional-window totals and the early 2016 / 11 cell at 0.3 pp. Its 24- and 36-board raw moments are added before normalization. The 14 include 2016 / 04 at 0.2 pp overall, reconstructed from all three ordinary stops. Derived rows are excluded from training.

| Center | 2015 / 02 · 0.2 | Previous 22 | Previous 14 |
|---|---:|---:|---:|
| trim_year | 0.079615 / 0.095907 | 0.022286 / 0.071433 | 0.005824 / 0.064971 |
| 24-board increment 0.016 → 0.008 | 0.075286 / 0.092228 | 0.023721 / 0.072280 | 0.005815 / 0.064963 |
| Signal coefficient 0.10 → 0.14 | 0.075986 / 0.095131 | 0.021729 / 0.075277 | 0.006644 / 0.069090 |
| Equal weights | 0.000697 / 0.054415 | 0.000885 / 0.073104 | 0.001826 / 0.070381 |
| guard_year | 0.021522 / 0.053180 | 0.009613 / 0.057419 | 0.001223 / 0.051644 |
| Exclude evaluated year from refit | 0.162020 / 0.167923 | 0.090092 / 0.110700 | 0.063647 / 0.096120 |

Halving the increment worsened both means for the 22. Restoring the signal coefficient worsened their RMSE. Equal weights produced less bias on the 22, with higher RMSE than trim_year. We chose the weighted fit to reduce both errors against trim_year while retaining previous gains. Settings were selected on historical data.

**Year exclusion failed.** Across the 128 development cells, removing the evaluated year from this center refit increased mean absolute bias from 0.007028 to 0.085011 pp and RMSE from 0.054333 to 0.110139 pp. Mean absolute bias reached 0.137309 on XMC2015 and 0.032714 on XMC2016. The pilot and tuning still reflect both years. This check concerns center sensitivity only. The same-panel replay cannot establish 95% coverage on an unseen year or device.

## How the method works

The [fit](../../src/guard48_fit.py) reuses the previous 96 features and keeps coefficient 13 at zero. The full fit uses one vector for each target with MSE and ridge weights 0.0003 and 10⁻⁹. For the shared vector, each squared cell bias receives weight proportional to (previous bias² + 0.0002²)^−0.6 normalized to mean one. Small previous biases receive more protection. The MSE term weights cells equally with coefficient 0.005, and the diagonal penalty is 10⁻⁶. Window sensitivity combines 60% of the previous local fit excluding that window across both years and 40% of the new shared vector. The shared vector and widths use all windows. The CLI uses the available historical fit for a window outside the ten studied.

The width regression starts from absolute error divided by bridge half width. It fits 102 features with penalty 0.002 on standardized slopes and scales the result by 2.46. Three updates regress each group's 95th percentile residual on mean features, averaging individual and group Gram matrices to control the size of the update. The predicted ratio is clipped to 0.15–1.00. Of 128 training groups, 119 had at least 200 draws, giving 319,337 rows. [Calibration](../../results/guard48/calibration.csv) includes all 176 cells, including the nine small groups.

Calibration sets a common floor per scope and target from the overall and early cells. It raises this floor only where the observed stop requires more width. At 0.5 pp the shared rule uses 1.12, 1.19 and 1.46 for 24, 36 and 48 boards. Applying 1.46 throughout would widen early intervals. At 0.2 pp all three receive 1.17. The most demanding cells still set a lower limit on width across easier windows. Every assignment uses its actual stop, including those pooled for aggregate rows. The [protocol](validation/GUARD48_PLAN.md) gives the rounding margins.

## Reproduction

The CLI uses the standard library. Choose the scope before measuring. The names `new-year` and `new-window` are retained for compatibility. Both settings incorporate development information from both years.

```sh
python3 src/guard48.py --group focus6 --method guard_year
python3 src/guard48.py --group window02
python3 src/guard48.py --group focus3
python3 src/guard48.py --group other8
python3 src/guard48.py --group prior22
python3 src/guard48.py --view diagnosis --group prior22 --method guard_year
python3 src/guard48.py --group prior14
python3 src/guard48.py --group rare
python3 src/guard48.py --group total --sample confirm
python3 src/guard48.py --view historical --focus
python3 src/guard48.py --view diagnosis --method guard_year --focus
python3 src/guard48.py --view ablation --focus --format csv
python3 src/guard48.py --view xmc --method guard_window --stop 48
python3 src/guard48.py --view extra --method guard_year
python3 src/guard48.py --view calibration --chip XMC2015_block_08 --method guard_year --target-rmse 0.5
python3 src/guard48.py --view budget
python3 src/guard48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/guard48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope new-year
```

Replaying the study requires NumPy and a C++17 compiler. The audit rebuilds the historical moments, verifies the frozen fits and calibration factors, and writes the control tables.

```sh
python3.12 -B src/guard48_audit.py --workers 2
python3.12 -B src/guard48_study.py ordinary --workers 2
python3.12 -B src/guard48_study.py rare --workers 2
python3.12 -B src/guard48_study.py extra --workers 2
python3.12 -B src/guard48_report.py
python3.12 -B -m unittest discover -s tests -p test_guard48.py
```

## Signed errors in the 22 shared-rule cells

A positive signed error indicates overestimation. The last column is pooled observed coverage after the change.

| Year / window | Target | Stop | Signed bias | RMSE | Coverage |
|---|---:|---|---:|---:|---:|
| 2015 / 03 | 0.2 | all | 0.00960 → 0.00051 | 0.05629 → 0.04775 | 98.240% |
| 2015 / 03 | 0.3 | all | 0.00776 → 0.00006 | 0.06226 → 0.05368 | 97.939% |
| 2015 / 03 | 0.4 | all | 0.00593 → -0.00100 | 0.07137 → 0.06184 | 97.696% |
| 2015 / 03 | 0.5 | all | 0.00430 → -0.00021 | 0.07138 → 0.06205 | 97.621% |
| 2015 / 06 | 0.5 | all | 0.03939 → 0.01603 | 0.07894 → 0.06220 | 97.205% |
| 2015 / 07 | 0.2 | all | -0.03503 → -0.01612 | 0.06832 → 0.05077 | 97.237% |
| 2015 / 09 | 0.3 | all | 0.00295 → 0.00043 | 0.06300 → 0.05228 | 97.235% |
| 2015 / 09 | 0.4 | all | 0.00011 → -0.00047 | 0.07196 → 0.06108 | 96.764% |
| 2015 / 09 | 0.5 | all | -0.00157 → 0.00031 | 0.07197 → 0.06113 | 96.735% |
| 2015 / 10 | 0.2 | all | -0.02066 → -0.00752 | 0.05979 → 0.04803 | 97.321% |
| 2015 / 10 | 0.3 | all | -0.02332 → -0.00802 | 0.06654 → 0.05438 | 96.877% |
| 2015 / 10 | 0.4 | all | -0.02546 → -0.00887 | 0.07539 → 0.06321 | 96.580% |
| 2015 / 10 | 0.5 | all | -0.02680 → -0.00797 | 0.07595 → 0.06328 | 96.510% |
| 2016 / 02 | 0.2 | all | 0.00602 → 0.00005 | 0.05159 → 0.04371 | 97.667% |
| 2016 / 02 | 0.3 | all | 0.00481 → 0.00021 | 0.05732 → 0.04988 | 97.129% |
| 2016 / 02 | 0.4 | all | 0.00291 → -0.00036 | 0.06488 → 0.05820 | 96.633% |
| 2016 / 02 | 0.5 | all | 0.00068 → 0.00020 | 0.06489 → 0.05836 | 96.567% |
| 2016 / 07 | 0.2 | all | -0.06386 → -0.03400 | 0.08561 → 0.05893 | 95.314% |
| 2016 / 07 | 0.3 | all | -0.06672 → -0.03492 | 0.09209 → 0.06466 | 95.229% |
| 2016 / 07 | 0.4 | all | -0.06914 → -0.03621 | 0.09979 → 0.07257 | 95.522% |
| 2016 / 07 | 0.5 | all | -0.07041 → -0.03527 | 0.10079 → 0.07219 | 95.485% |
| 2016 / 11 | 0.3 | early | 0.00332 → 0.00159 | 0.05978 → 0.04262 | 97.793% |
