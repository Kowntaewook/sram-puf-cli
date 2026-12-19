# Correcting bias at rare stops and under changes in chip composition

[Reports](README.md) · [Korean](../ko/response48.md) · [Previous study](shift48.md) · [XMC plan](validation/RESPONSE48_PLAN.md) · [External plan](validation/RESPONSE48_EXTERNAL.md) · [Follow-up](validation/RESPONSE48_STABLE.md) · [Tables](../../results/response48/)

**Both earlier XMC losses and all 19 external losses improved against their immediate predecessors.** Over 176 complete XMC cells mean absolute bias fell 4.56% and mean RMSE fell 0.70%. Across 192 known external stop cells the corresponding reductions were 4.46% and 0.86%. Three XMC and 25 external cells regressed on both measures. All 2,976 pooled stop cells exceeded 95% observed coverage under the original 48-chip budget and widths.

We estimate the mean chip mismatch rate across all 36 pairs of nine readings on the retained panel. Absolute bias is the magnitude of a cell's mean signed error. RMSE is calculated within each cell before averaging. The unit is a percentage point (pp). Joint wins and losses require both metrics to move strictly in the same direction. Groups overlap. The paired comparisons use the same assignments within each study. Different studies use new random assignments of known chips.

## Why both XMC errors increased

Both [historical losses](../../results/response48/historical.csv) came from window 08, target 0.5, stop 48. Only 0.143% and 1.325% of ordinary draws reached that stop. Both years used 180,000 conditional draws each. For prior error e and extra correction u, the MSE change is Var(u) + 2 Cov(e,u) + the change in squared bias. The table compares variance → shift. The last four columns use millionths of a squared pp.

| Year | Signed bias | Var(u) | 2 Cov(e,u) | Variance change | Squared bias change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2015 | −0.001705 → −0.004694 | 59.42 | −69.99 | −10.57 | +19.13 |
| 2016 | +0.000186 → −0.003214 | 72.54 | −71.71 | +0.83 | +10.29 |

The correction shifted both means down by about 0.003 pp. In 2015 squared bias grew more than variance fell. In 2016 the estimate crossed zero and variance barely changed. Each loss recurred under seven of ten omissions. A retrospective calculation applying 44% of the increment to both years improved window 08 but increased both errors in window 04 at the same target and stop.

The [frozen XMC rule](https://github.com/Kowntaewook/sram-puf-cli/commit/cbe059579bd460cdcb49ae7f8aadd1c2ce87b023) scales the previous increment by the half-width. Its signed, absolute and squared values plus 16 interactions extend the previous 93 terms. Of 112 coefficients, 111 survive rounding. The [fit](../../src/response48_fit.py) uses 2,800 pilot rows per cell with some reuse of rare samples. Live increments are capped at 15% of the half-width. The fallback stays unchanged. Both years informed development. Omissions refit only the two underlying candidates.

### XMC results for shift → response

The [summary](../../results/response48/summary.csv) tracks fixed groups from earlier runs. Complete includes ordinary, early and exact stop cells. Deletion omits one training window at a time. Holdout covers the first window and supplement covers additional windows.

| Group | Cells | Absolute bias | RMSE | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: |
| loss2 | 2 | 0.004104 → 0.000780 | 0.056548 → 0.055974 | 2 / 0 |
| loss2 × 10 | 20 | 0.005728 → 0.004027 | 0.057114 → 0.056573 | 15 / 2 |
| loss8 | 8 | 0.011663 → 0.010243 | 0.050842 → 0.050476 | 3 / 0 |
| loss11 | 11 | 0.007475 → 0.006404 | 0.048459 → 0.048340 | 11 / 0 |
| loss2015 | 4 | 0.039645 → 0.036011 | 0.061885 → 0.060308 | 4 / 0 |
| loss2016 | 4 | 0.002495 → 0.002406 | 0.044991 → 0.044762 | 3 / 0 |
| prior104 | 104 | 0.015405 → 0.014431 | 0.050745 → 0.050205 | 67 / 0 |
| complete | 176 | 0.015287 → 0.014590 | 0.051068 → 0.050708 | 95 / 3 |
| deletion | 1760 | 0.016125 → 0.015433 | 0.051420 → 0.051054 | 985 / 81 |
| holdout | 8 | 0.032703 → 0.032706 | 0.066550 → 0.066548 | 0 / 0 |
| supplement | 1872 | 0.023280 → 0.021904 | 0.056422 → 0.056060 | 1003 / 316 |

Both losses improved on both streams. The [adjusted paired intervals](../../results/response48/diagnosis.csv) support both gains for 2015. In 2016 RMSE fell only 0.000022 pp and the MSE interval includes zero. The intervals support 92 of 95 joint wins in the complete comparison. Against variance, 103 of 104 prior joint wins remain, with one mixed result.

The three new losses had absolute bias increases below 0.000020 pp. Each adjusted bias interval includes zero. The RMSE increases were 0.000278 pp (2015/04, 0.2, 36), 0.000143 (2015/11, 0.4, 48) and 0.000146 (2016/07, 0.2, ordinary). The first and third recurred in both streams. [Maximum RMSE gaps](../../results/response48/gaps.csv) across omissions fell from 0.004593 to 0.004446 pp with 2015 training and from 0.006903 to 0.006022 pp with 2016 training.

## Why 19 external cells regressed

The [historical comparison](../../results/response48/external_history.csv) uses partial → tilt_free over the AuthentiMem windows 2–10 and 11–19. All 19 losses were early stops, with positive signed bias in 17. Mean absolute bias rose from 0.045686 to 0.100242 pp and RMSE from 0.209501 to 0.249533 pp. Squared bias accounted for 60.0% of the mean MSE increase. At 0.3 variance fell slightly. At 0.2 the spread of the estimates also increased, especially at 36.

| Target | Stop | Cells | Squared bias change | Variance change |
| ---: | ---: | ---: | ---: | ---: |
| 0.2 | 24 | 3 | +0.003730 | +0.008160 |
| 0.2 | 36 | 7 | +0.017554 | +0.015634 |
| 0.3 | 24 | 5 | +0.007759 | −0.000665 |
| 0.3 | 36 | 4 | +0.005638 | −0.000105 |

### What the 11.31% increase means

In upper20 we removed 20 chips scoring at least 6% and below 9% from 345. All 24 tilt_free biases were positive. The [old slope](../../src/shift48_external.py) on that band's observed share drops from 0.965 at 48 chips to 0.109 at target 0.2 and 24 chips, holding the other regressors fixed. The direct response to a depleted upper band weakens at rare early stops. This sensitivity and the observed decomposition support the explanation, with other correlated features also changing.

With equal stop weights, mean absolute bias rose **0.096750 → 0.107696 pp (+11.31%)**. At 24 and 36 chips the increases of 0.03377 and 0.01842 pp outweighed the 0.01935 pp decrease at 48. At ordinary frequencies the change was **0.104849 → 0.105477 pp (+0.60%)**. We compute ordinary errors directly from unconditioned draws.

## Two external comparisons

The [first fit](https://github.com/Kowntaewook/sram-puf-cli/commit/32a6408ddcfca64508fb59b0b63d86e4acd4d16a) predicts the panel mean directly from 126 terms covering the mean, spread, observed band shares and interactions with the stopping count and target. At an early stop, the estimate may use already paid reservations extending beyond that stop. It uses no additional measurements, manufacturer, chip ID or historical frequencies as inputs. Frame size sets the radius. Estimates may exceed the observed sample range and are clipped to 0–100%. Coefficients encode earlier data.

The [first comparison](../../results/response48/aggregate.csv) against tilt_free improved all 19 in both streams. Across those 19, mean absolute bias fell 43.33% and RMSE fell 15.72%. Eight still lost both metrics against partial. Across 192 cells the reductions were 5.71% and 1.58%. There were 79 joint wins and 40 joint losses. Of the latter, 35 were among the prior 111 gains. In thin_low both means increased. In upper20 absolute bias went from 0.108458 to 0.093507 pp and RMSE from 0.212653 to 0.210268 pp. Across the three first withheld compositions both averages fell under equal stop weighting, but ordinary RMSE rose 0.43%.

For the [follow-up](https://github.com/Kowntaewook/sram-puf-cli/commit/782a92deb2e12b92a314250bf79d06d60e4ff449) we fitted a regularized residual on top of tilt_free using the same 126 terms. The [loss function](../../src/response48_pilot.py) penalizes regressions on the 19, the prior 111 gains, individual composition averages, each stop, and ordinary RMSE. These are soft targets. Development used the original eight frames and both windows with 16,000 ordinary and 1,600 conditional draws per rare cell in each frame and window. We explored several penalty weights.

In each evaluation stream, window and composition we sampled 50,000 ordinary assignments, plus 3,000 independent conditional assignments per rare cell for the five rare cells. The two streams are pooled by trial count. The three cohorts are reported separately.

- **known** covers the previous eight compositions, including the 345 original chips and thin_low with 40 of 80 scores below 1% removed.
- **held** removes 15 low and five upper, five low and 15 upper, or ten middle and ten upper chips. These three compositions were withheld from the first fit. We saw their results before designing stable.
- **new** removes ten low and ten middle or 15 middle and five upper chips. Both were first evaluated after freezing stable. Low is below 1%, middle is 1% to below 3% and upper is 6% to below 9%. All five held and new removals select the same IDs across windows, using the first window, and leave 325 chips.

### Follow-up results for tilt_free → stable

| Group | Cells | Absolute bias | RMSE | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: |
| known / loss19 | 19 | 0.100076 → 0.083646 | 0.250075 → 0.236408 | 19 / 0 |
| known / prior111 | 111 | 0.082291 → 0.081666 | 0.231420 → 0.230308 | 38 / 21 |
| known / ordinary | 64 | 0.066371 → 0.065323 | 0.206242 → 0.205033 | 23 / 5 |
| known / stops | 192 | 0.078529 → 0.075026 | 0.228531 → 0.226567 | 75 / 25 |
| known / 24 | 64 | 0.083878 → 0.079424 | 0.251133 → 0.248734 | 25 / 8 |
| known / 36 | 64 | 0.088471 → 0.083425 | 0.234254 → 0.233054 | 26 / 11 |
| known / 48 | 64 | 0.063239 → 0.062227 | 0.200208 → 0.197911 | 24 / 6 |
| held / ordinary | 24 | 0.037239 → 0.035138 | 0.188724 → 0.189320 | 10 / 1 |
| held / stops | 72 | 0.045718 → 0.041679 | 0.212088 → 0.212169 | 26 / 10 |
| new / ordinary | 16 | 0.078583 → 0.081869 | 0.198384 → 0.195007 | 2 / 1 |
| new / stops | 48 | 0.071887 → 0.067502 | 0.225700 → 0.221101 | 16 / 5 |

In both streams the 19 losses improved on both metrics. Mean absolute bias fell 16.42% and mean RMSE fell 5.47% in this group. [Against partial](../../results/response48/stable_aggregate.csv), stable still lost both in 15 of those 19 and in 17 of all 192. It retained 109 joint wins in the prior 111 with no joint losses against partial in that group. The following comparison uses the same follow-up draws.

| Method | Absolute bias, 192 | RMSE, 192 | Joint losses vs tilt_free | Both worse than partial among 19 |
| --- | ---: | ---: | ---: | ---: |
| tilt_free | 0.078529 | 0.228531 | — | 19 |
| constant | 0.077108 | 0.229196 | 30 | 7 |
| early_only | 0.077461 | 0.223014 | 16 | 7 |
| response | 0.073827 | 0.225080 | 39 | 7 |
| stable | 0.075026 | 0.226567 | 25 | 15 |

For targets 0.2 and 0.3 at 24 or 36, constant subtracts 0.05 pp and early_only switches to response. Both use tilt_free elsewhere. Under equal stop weights, early_only increased thin_low to 0.185523 pp absolute bias and 0.304999 pp RMSE. Direct response gave the smallest overall absolute bias and early_only the lowest RMSE among these five. We favor stable when retaining the earlier gains matters because it also lowers both averages on prior111 and thin_low. Select the estimator before measurement.

- In [upper20](../../results/response48/stable_summary.csv), absolute bias fell **0.107886 → 0.093584 pp (13.26%)** and RMSE fell **0.212602 → 0.211117 pp (0.70%)**. Both means fell separately at 24, 36 and 48 chips. Partial reached 0.097302 and 0.260211 pp. Under ordinary frequencies, stable reduced absolute bias 9.53% but increased RMSE 0.14%.
- In thin_low the changes were 0.172141 → 0.170674 pp and 0.295185 → 0.293539 pp. At 36 both rose. Six of eight known compositions improved on both averages. Absolute bias rose slightly in low20 and RMSE in thin_high.
- In held, mean RMSE rose 0.038%. In new, both compositions improved both averages under equal stop weights. Together their absolute bias and RMSE fell 6.10% and 2.04%. Their ordinary absolute bias rose 4.18% and their 48-chip absolute bias rose 5.53%. The [observed differences](../../results/response48/stable_diagnosis.csv) have no individual significance tests here.

## Coverage and budget

Minimum observed coverage by stop, counting invalid intervals as misses. Each stop covers 888 [XMC](../../results/response48/stops.csv) and 104 [external](../../results/response48/stable.csv) pooled cells. The first external evaluation also passed all 264 cells with a minimum of 99.20%.

| Estimator | 24 chips | 36 chips | 48 chips | Lowest adjusted Wilson bound |
| --- | ---: | ---: | ---: | ---: |
| XMC response | 97.64% | 97.49% | 97.44% | 97.04% |
| AuthentiMem stable | 99.36% | 99.18% | 99.39% | 99.06% |

One-sided bounds are adjusted by the existing XMC comparison families and by 24 exact cells per external composition. Widths stayed fixed, averaging 0.331009 pp for complete XMC and 1.572993 pp for the known external stop cells. Coverage remains conservative. New chips or manufacturers may behave differently.

No method added measurements. All paired costs and schedules were retained with a maximum of 48 chips. In [180,000 ordinary cost trials per XMC panel](../../results/response48/budget.csv), mean devices were 32.39 and 33.21. Relative to fixed46, 2015 power cycles fell from 3,235.96 to 2,249.72 (30.48%) and 2016 modeled cost from KRW 1,906,433 to 1,364,220 (28.44%). Known external frames averaged 44.91 devices and 305.73 readings. The reservation can exceed the stopping count.

## Run the CLI

Use the standard library for saved reports and live calculations. Select the scope and external estimator in advance. The sample JSON illustrates the format.

```sh
python3 src/response48.py --group loss2
python3 src/response48.py --view historical --family complete --group loss2
python3 src/response48.py --view diagnosis --group loss2
python3 src/response48.py --family deletion --group loss2
python3 src/response48.py --view gaps
python3 src/response48.py --view budget
python3 src/response48.py --view stops --method response
python3 src/response48.py --view external_history --group loss19
python3 src/response48.py --view external_history --change upper20
python3 src/response48.py --view aggregate --group loss19
python3 src/response48.py --view external_summary --change upper20 --group stops
python3 src/response48.py --view stable_aggregate --group loss19
python3 src/response48.py --view stable_aggregate --method stable
python3 src/response48.py --view stable_aggregate --group stops --cohort new
python3 src/response48.py --view stable_summary --group stops --change upper20
python3 src/response48.py --view stable_diagnosis --group loss19
python3 src/response48.py --view stable --method stable --change thin_low --stop 36 --target-rmse 0.2
python3 src/response48.py --schedule --total 143 --target-rmse 0.5 --seed 123
python3 src/response48.py --input examples/center48.json --scope xmc --source XMC2016 --total 143 --target-rmse 0.5 --stop 24
python3 src/response48.py --input examples/center48.json --scope external --estimator stable --total 143 --target-rmse 0.5 --stop 24
```

Full reproduction needs [dependencies](../../requirements.txt), a C++17 compiler and the original [data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download) in `raw/authentimem/`. The reader checks its checksum.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/response48_fit.py
python3.12 -B src/response48_study.py --workers 4
python3.12 -B src/response48_pilot.py --data raw/authentimem/data.mat --workers 5
python3.12 -B src/response48_mixture.py --data raw/authentimem/data.mat --workers 5
python3.12 -B src/response48_pilot.py --data raw/authentimem/data.mat --workers 3 --stable
python3.12 -B src/response48_mixture.py --data raw/authentimem/data.mat --workers 6 --stable
python3.12 -B src/response48_report.py
python3.12 -B -m unittest discover -s tests -p test_response48.py
```
