# Variance at 36 boards and bias in the first nine records

[Korean edition](../ko/band48.md) · [Plan](validation/BAND48_PLAN.md) · [Previous study](order48.md) · [Methods](../../METHODS.md) · [All tables](../../results/band48/)

**Absolute bias and RMSE at 36 fell in all four windows versus order48 trained on the same single source.** In the two original windows, RMSE was also 28.81% and 33.86% lower than the align48 model that trained on both. Natural bias in records 01–09 fell substantially. We could not establish a bias advantage over selective48 there.

## Two different causes

[Reproduction and decomposition](../../results/band48/diagnosis.csv) attribute 99.55% and 99.57% of the 36-board MSE gap on records 02–10 and 11–19 to variance. Among samples reaching 36, the population maximum was present in 95.88% and 100%. The standard deviation of the sample maximum dropped from 0.535 and 0.608 pp in ordinary draws to 0.044 and effectively zero. The joint model could weight these stable extremes directly. The previous order48 fit used ordinary draws and omitted the boards driving the first test. Simply restoring those boards raised its RMSE to 0.03804 and 0.03581 pp. The variance decomposition is exact. Training and feature differences may both explain the pattern.

[In 01–09](../../results/band48/effects.csv), 19,992 of 20,000 ordinary draws stopped at 24. They contributed −0.034351 pp of the −0.034368 pp natural bias. The eight pairs containing the first record averaged 0.26851 pp above the full pair mean. In the other windows the largest absolute deviation for any record was 0.02127 pp. Before changing orientation, clipping or applying gates, the expected contributions of the mean, minimum and maximum terms in the previous linear score were +0.047484, −0.006494 and −0.075733 pp. Their sum of −0.034743 pp explains most of the bias. The data identify a record effect but do not establish its physical cause.

## Estimator and comparators

We select boards with average pair scores more than 0.25 and less than 0.50 pp away from the minimum pair score. A source ratio relates the average distance in that group to the full population average. We revert to order48 with fewer than three members. The rule orients reflected scores consistently.

When at least 12 boards agree on a prominent record, we apply a separate ratio based on medians. We restore the mean-minus-median residual to keep the original target. At 36, each of the one or two boards that drove the first check receives weight 1/345 for this residual. In [ablations](../../results/band48/ablation.csv), mean-only calibration gave −0.049564 pp natural bias for 01–09. At 36, equal residual weights yielded +0.030748 pp bias and the adjusted weights yielded +0.004522 pp.

We [froze the estimator](https://github.com/Kowntaewook/sram-puf-cli/commit/7c6ec83) before the new replays. All four original comparisons informed design. [Matched comparisons](../../results/band48/precision.csv) use 40,000 ordinary draws and 6,000 separate draws conditional on stopping at 36 per window. Errors are in pp. The bias column compares order48 with band48. The joint reference saw both original windows.

| Training → test | order48 RMSE | Joint RMSE | band48 RMSE | Absolute bias | Coverage |
|---|---:|---:|---:|---:|---:|
| 11–19 → 02–10 | 0.032649 | 0.019519 | **0.013896** | 0.001824 → 0.000855 | 98.217% |
| 02–10 → 11–19 | 0.030811 | 0.018509 | **0.012243** | 0.000745 → 0.000091 | 97.833% |
| 11–19 → 01–09 | 0.043899 | 0.119609 | **0.029739** | 0.028494 → 0.004522 | 98.733% |
| 02–10 → 12–20 | 0.029752 | 0.027526 | **0.011954** | 0.001397 → 0.000649 | 98.100% |

Both observed errors fell in [12 paired comparisons](../../results/band48/pairs.csv) covering natural stopping, 24 and 36. After multiplicity adjustment, all 12 supported lower RMSE and five supported both reductions. At 36 for 02–10, absolute bias exceeded the joint model's 0.000108 pp. See [secondary contrasts](../../results/band48/references.csv) and [translations and reflection](../../results/band48/transfer.csv).

### Did the rule beat selective48 on records 01–09?

In [400,000 separate ordinary draws](../../results/band48/zoom.csv), absolute bias was 0.034282, 0.000115 and 0.000107 pp for order48, band48 and selective48 respectively. RMSE was 0.049081, 0.029418 and 0.078880 pp. A post-scoring Monte Carlo diagnostic estimated absolute biases of 0.000061 and 0.000035 pp for the latter two. The [paired bias contrasts](../../results/band48/contrast.csv) leave the sum compatible with zero. The absolute-bias ordering remains uncertain and switched between 40,000 and 400,000 draws.

## Cost and coverage

| Stop | Conditions | Minimum across two replays | Unchanged mean width (pp) |
|---:|---:|---:|---:|
| 24 | 45 | 95.825% | 0.271429 |
| 36 | 6 | 97.733% | 0.882581 |
| 48 | 4 | 98.930% | 0.575990 |

All 55 supported conditions exceeded 95% in both replays. The [minimum simultaneous one-sided Wilson bounds](../../results/band48/summary.csv) were 95.556% and 95.361%. Ordinary draws alone had 11/12 hits at 36 for 02–10 in the first replay and 15/15 in the second. Separate conditional samples meeting the 3,000 support threshold never contribute to natural frequencies. Coverage is empirical under the specified simulation.

Point estimates changed in four of the 55 conditions per replay. Averaging the two equal-cell summaries, absolute bias and RMSE fell 0.19% and 2.01%. Across 48 natural conditions they fell 9.50% and 1.35%. For 11–19 at 36 in the second replay, absolute bias rose slightly from 0.000124 to 0.000158 pp.

[Measurement charges](../../results/band48/cost.csv) and every interval endpoint stayed fixed. At target 0.2 pp both early stops use 36 boards including reservations and 324 records. The maximum across conditions is 48. Eligibility checks allowed reuse of historical and M3 scores and invoices. M3 retains the modeled 37.16% reduction in starts against fixed46. Monetary savings at equal accuracy remain unverified.

## Sixteen combinations first scored after freezing

We dropped one interior record from 01–10 or 11–20. In the [change table](../../results/band48/changes.csv), average natural absolute bias fell from 0.018947 to 0.006071 pp and RMSE from 0.040798 to 0.023274 pp. Including the supplement, all 32 conditions at 24 or 36 had lower RMSE. Both errors fell in 26. Absolute bias rose when dropping 13, 14 or 19 at 24 and 13, 15 or 19 at 36. Natural bias regressions were drops 13, 14 and 19.

With record 17 omitted, [one in ten million ordinary proposals](../../results/band48/overlap.csv) stopped at 36. [Conditional sampling](../../results/band48/supplement.csv) and replication each yielded 2,972 hits in 3,000 draws. We retain the 31-cell summary separately and include only the first supplement in the completed 32-cell summary. Its minimum coverage is 97.733%. In a cross-check on 11–19, ordinary and exponentially tilted rejection yielded 97.933% and 97.867% coverage.

These are simulations with between-board SD set to 0.50 pp on the same 345 AuthentiMem boards. Windows share records and the additional tests share assignments. Transfer to other device types, different panel compositions and untransformed scores remains unverified.

## Reproduction

Run from the root with the standard library. For external input select the historical source, 02–10 (`early`) or 11–19 (`late`), ahead of evaluation.

```sh
python3 -BS src/band48.py --view precision --stop 36
python3 -BS src/band48.py --view zoom
python3 -BS src/band48.py --view contrast
python3 -BS src/band48.py --phase confirm --method band48
python3 -BS src/band48.py --phase completed --method band48
python3 -BS src/band48.py --view changes --phase completed
python3 -BS src/band48.py --view supplement --method band48
python3 -BS src/band48.py --scope external --fit early --input examples/center48.json --total 345 --target-rmse 0.5 --stop 24 --format json
```

Recomputation requires the research dependencies and original [AuthentiMem](range48.md) and [M3](m3_48.md) data. Skip the first command to retain the frozen ratios.

```sh
python3 src/band48_fit.py --auth raw/authentimem/data.mat
python3 src/band48_study.py --auth raw/authentimem/data.mat --m3 raw/m3
python3 -m unittest discover -s tests -p 'test_band48.py'
```
