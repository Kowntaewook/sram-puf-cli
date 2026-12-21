# Estimating mismatch without board histories

[Korean edition](../ko/quota48.md) · [Plan](validation/QUOTA48_PLAN.md) · [Previous study](lean48.md) · [Equations](../../METHODS.md) · [Tables](../../results/quota48/)

**The current-only estimator covered the reference in at least 95% of assignments in all 264 conditions grouped by actual board count.** Across the 240 original stop conditions, quota48 reduced mean width by 44.05% and mean absolute bias by 92.12% against lean48. Mean RMSE increased by 43.02%. This matters when matching board histories are available.

## Why the previous errors increased

We first fixed the 86 original conditions where lean48 increased absolute bias against native48 and the nine additional cases where both errors increased in the [previous comparison](../../results/lean48/changes.csv). The [signed decomposition](../../results/quota48/diagnosis.csv) adds the historical mean minus the current truth, the restored contribution of a prominent record and the current core update.

- **59 without record 01.** The historical gap had the same sign as the final bias in all 59. Even using all nine historical records left all 59 above native48 in absolute bias. The starting mean accounts for more of the problem than screening the historical records.
- **27 with record 01.** The mean gap was −0.542084 pp. Restoration added 0.531056 pp and the update added 0.001235 pp, leaving −0.009793 pp. Variance decreased in all 86 original cases. Only one had higher RMSE. The previous multiplicity checks supported 57 absolute bias increases.
- **Nine additional cases.** All combined record 02 with 04–10 and 20. The counts at 24, 36 and 48 were four, four and one. Restoration of 0.000870 pp and an update of 0.001596 pp left −0.062534 pp from a gap of −0.064999 pp. The core update is capped at ±0.025 pp. Mean squared bias increased by 0.000933 pp², more than the 0.000499 pp² fall in variance. Six joint losses had support in the earlier simultaneous checks.

This accounting identifies the source of estimation error. The underlying chip physics remains unknown.

## Two designs using current measurements

The target averages all 36 pairwise bit mismatch rates for nine specified records per board, then averages over the 345 AuthentiMem RTNV boards. The original schedule tested for stopping as 24, 36 and 48 boards became available. The replacement measures three randomly selected boards nine times each and sets a nominal size based on their dispersion. It then samples from 15 inventory strata. The three pilots enter the total once each. Each remaining stratum contributes its remaining size times its sample mean.

- **quota48** uses no historical records or board scores at runtime. Its [counts and interval radii](../../results/quota48/plans.csv) use dispersion from four development windows on this same panel. Development data still influence the design.
- **even** needs no fitted plan file. It cycles through the strata and uses a heuristic radius. Both designs need a known inventory with part labels and counts.
- **simple** takes a plain mean of all paid current boards on the original schedule, with a finite-population normal interval. **lean48** reuses 2,103 or 2,115 historical measurements alongside that original schedule.

## The 240 stop conditions in 20 original windows

The [cell results](../../results/quota48/cells.csv) have equal weights. Absolute bias is the magnitude of the mean signed error in a condition. Individual absolute errors measure a different quantity. Errors and widths are in percentage points.

| Method | Absolute bias | RMSE | Width | Mean coverage | Minimum | At least 95% |
|---|---:|---:|---:|---:|---:|---:|
| lean48 | 0.015753 | 0.089478 | 1.15283 | 99.99% | 99.82% | 240 |
| simple | 0.414561 | 0.750021 | 1.55678 | 66.45% | 10.00% | 28 |
| even | 0.001778 | 0.189699 | 1.57167 | 99.97% | 99.77% | 240 |
| **quota48** | **0.001242** | **0.127974** | **0.64500** | **98.73%** | **97.33%** | **240** |

Mean positive excess above 95% fell from 4.991 pp for lean48 to 3.727 pp for quota48. The simple estimator had a mean shortfall of 28.640 pp. Against even, quota48 reduced RMSE and width in all 240 conditions. Absolute bias also fell in 152.

## Comparison against the historical estimator

[Means](../../results/quota48/summary.csv) read from lean48 to quota48. The labels 24, 36 and 48 denote nominal decisions. The designs use different sampling laws, so the comparison is descriptive across conditions. Natural includes all ordinary assignments. Held and extra refer to two previously reserved combinations and two additional combinations respectively.

| Group | Cells | Absolute bias | RMSE | Width | New minimum coverage |
|---|---:|---:|---:|---:|---:|
| 24 | 80 | 0.017221 → 0.001642 | 0.098715 → 0.153825 | 1.23250 → 0.75500 | 97.33% |
| 36 | 80 | 0.019314 → 0.001372 | 0.095710 → 0.125808 | 1.17500 → 0.63500 | 97.55% |
| 48 | 80 | 0.010724 → 0.000711 | 0.074009 → 0.104290 | 1.05100 → 0.54500 | 97.57% |
| loss86 | 86 | 0.010874 → 0.001209 | 0.057415 → 0.123483 | 1.14630 → 0.63163 | 97.57% |
| other154 | 154 | 0.018478 → 0.001260 | 0.107383 → 0.130482 | 1.15648 → 0.65247 | 97.33% |
| natural | 80 | 0.010802 → 0.000665 | 0.074263 → 0.123531 | 1.06590 → 0.61656 | 97.54% |
| held | 24 | 0.030138 → 0.001119 | 0.115346 → 0.130097 | 1.15283 → 0.64500 | 97.67% |
| extra | 24 | 0.066922 → 0.001292 | 0.132679 → 0.136327 | 1.15283 → 0.64500 | 97.22% |
| loss9 | 9 | 0.062251 → 0.001201 | 0.064256 → 0.140240 | 1.18489 → 0.67333 | 97.60% |
| other15 | 15 | 0.069724 → 0.001346 | 0.173733 → 0.133980 | 1.13360 → 0.62800 | 97.22% |

In the [240 original conditions](../../results/quota48/changes.csv), 223 had lower absolute bias, 108 had lower RMSE and 105 improved on both. Both errors rose in 14. Of the 86 earlier losses, 83 improved in absolute bias and 26 improved on both. The two new joint losses in this subset both omitted record 13, at 0.4 pp with 36 boards and 0.5 pp with 24. All nine additional losses saw lower absolute bias and higher RMSE.

### Why RMSE remains higher

For the 108 conditions including record 01, mean RMSE fell from 0.187945 to 0.139932 pp. Across the other 132 it rose from 0.008915 to 0.118190 pp. In these latter conditions the historical mean was already very close to the current truth. Removing that information exposes the estimator to variation in which boards are sampled.

The [design variance check](../../results/quota48/precision.csv) predicted a mean RMSE of 0.127895 pp across the original stops, close to the observed 0.127974 pp. An optimistic bound with perfect stratum dispersions, fractional allocation and no short-read noise averaged 0.109854 pp. In all 132 conditions omitting record 01, the estimated bound exceeded the observed lean48 RMSE. **This bound applies only to the residual mean estimator with these 15 strata and the same board counts.** Other current-only designs could behave differently.

The estimator is unbiased under the sampling design conditional on the three pilots. Observed biases across the 240 stops were within 2.88 Monte Carlo standard errors of zero. Small differences in measured absolute bias reflect finite simulation counts, so direction counts are descriptive.

## Actual boards and cost

Reservations are 36, 30, 24 and 24 for targets of 0.2, 0.3, 0.4 and 0.5 pp. The larger of the reservation and nominal count includes the pilots. The [supplemental analysis by actual count](../../results/quota48/paid.csv) covers all 24 windows.

| Paid boards | Conditions | Minimum coverage | Lowest simultaneous bound | At least 95% |
|---|---:|---:|---:|---:|
| 24 | 48 | 97.22% | 96.55% | 48 |
| 30 | 24 | 97.77% | 96.99% | 24 |
| 36 | 96 | 97.45% | 96.75% | 96 |
| 48 | 96 | 97.44% | 97.09% | 96 |

At 0.2 pp, both 24 and 36 decisions use 36 boards. We redrew 6,000 assignments conditional on paying for 36 with a separate seed to preserve the natural mixture. Other decisions map one-to-one to actual size within target. Bounds are Bonferroni-adjusted one-sided Wilson limits by method and phase.

[Ordinary costs](../../results/quota48/cost.csv) in the original windows fell from 46.18 to 41.24 boards and 309.53 to 294.72 records on average, down 10.69% and 4.78%. Maxima were 48 boards and 360 records. The new mean is 6.44% below the 315 records for always reaching 48 with the same reservations. These are counts of consumed measurements. We did not measure acquisition costs or elapsed time.

| Target in pp | Mean boards | Mean records | Record savings |
|---|---:|---:|---:|
| 0.2 | 48.00 → 46.74 | 360.00 → 356.22 | 1.05% |
| 0.3 | 48.00 → 43.34 | 324.00 → 310.01 | 4.32% |
| 0.4 | 47.37 → 39.22 | 286.12 → 261.65 | 8.55% |
| 0.5 | 41.33 → 35.67 | 268.00 → 251.00 | 6.34% |

## Scope and reproduction

After the [design freeze](https://github.com/Kowntaewook/sram-puf-cli/commit/d8f121a), the new method used 20,000 ordinary assignments per window and target. The 48-board results used the qualifying ordinary draws. Each early decision had 3,000 separate conditional assignments for the old design and 6,000 for the new design. All 288 nominal conditions for quota48 reached 95%, with a minimum phase-adjusted lower bound of 96.50%. The 16 original windows outside the four development windows had a minimum of 97.33%. These replays reuse boards and records. They cannot establish 95% coverage on a new lot.

```sh
python3 src/quota48.py --phase raw --group stops
python3 src/quota48.py --view diagnosis --group nine
python3 src/quota48.py --phase raw --group loss86
python3 src/quota48.py --view changes --group loss9 --method quota48 --reference lean48
python3 src/quota48.py --view cost --scenario records_01_09
python3 src/quota48.py --view precision --method quota48 --scenario drop_13
python3 src/quota48.py --view paid --stop 30 --method quota48 --format csv
```

Use Python 3.11 or later. Replace the example pilot values in the second command with the three measured scores in assigned order. Add a `score_pct` field to every row of the resulting full array with the mean mismatch percentage over all pairs at the assigned positions. Save it as `measurements.json`. Keep the predetermined seed and target. Add `--method even` to all three commands to use the cyclic allocation.

```sh
python3 src/quota48.py --schedule --target-rmse .4 --seed 17
python3 src/quota48.py --schedule --target-rmse .4 --seed 17 --pilot 1.1 2.5 5.2
python3 src/quota48.py --input measurements.json --target-rmse .4 --seed 17
```

Full replay requires NumPy, h5py and the hash-matched AuthentiMem file. Omit `--fast` without a C++17 compiler.

```sh
python3 src/quota48_study.py --auth raw/authentimem/data.mat --fast
```
