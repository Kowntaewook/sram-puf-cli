# Why the M3 correction failed and when to use the mean

[Korean edition](../ko/drift48.md) · [Plan](validation/DRIFT48_PLAN.md) · [First independent test](m3_48.md) · [Tables](../../results/drift48/) · [CLI](../../src/drift48.py)

**The correction pulled the estimate too far down on M3.** The new rule uses the reserved-board mean when the observed board scores cluster tightly. All eight reachable conditions exceeded 95% coverage again on new assignments of the same 154 boards. M3 informed this rule and now counts as development data.

## Where the error arose

We reproduced the [12 previous tables](../../results/m3_48/) from the two local windows of pair rates. The estimand is the equal-board average of the 36 pairwise bit mismatch rates from nine specified records. Ranks 2–10 and 11–19 are repeated measurements of the same boards. The frame mean enters scoring only.

The [stage trace](../../results/m3_48/trace.csv) gives 5.68804% for the reference across windows and 5.68801% for the reserved mean. Board SD was about 0.12 pp. There were no scores below 3% or at least 9%. The corresponding frequency terms of the [regression](../../src/shift48_external.py) vanished and the direct coefficient on the observed mean was 0.067276. The estimate was already down to 4.17709% at tilt_free. It reached 3.97096% at robust and 3.97028% at balanced. The last step shifted the average by just −0.00068 pp.

RMSE of balanced was **81.95 times** that of the reserved mean. Squared bias accounted for 99.993% of total mean squared error over eight cells. Even the highest upper endpoints missed the relevant reference by at least 0.65449 pp. [Changing one component at a time](../../results/drift48/summary.csv) gave 0% coverage with the old center and new width (old_new_width), and 100% with the reserved mean and old width (mean_old_width).

## Decision rule

1. Keep the existing checks at 24, 36 and 48 boards. Targets 0.2, 0.3, 0.4 and 0.5 pp reserve 36, 30, 24 and 24 boards respectively.
2. Compute each reserved board's mean over 36 pairs. Temporarily omit the board farthest from the reserved mean. Divide the remaining sample SD by √11 to express dispersion on one 12-board assignment block with one slot removed. Choose the simple mean at or below 0.2 pp and balanced above it. No manufacturer, reference or future measurements enter the decision.
3. **Include the omitted board** in the estimate and scale. For reservation n, frame size N and full reserved sample SD s, use radius max(0.05, 2.58 s √(1/n−1/N)) pp. For numerically identical reserved values also include all possible means with one unseen board scoring between 0 and 100×20/36 percent. A four-to-five split of nine binary observations gives at most 20 disagreeing pairs. This extension does not protect nearly constant groups or several hidden exceptions.

## Measured M3 windows

The [matched natural replay](../../results/drift48/cells.csv) equally weights the two windows and four targets. Absolute bias is the magnitude of the mean signed error in each cell. The mean_t control uses the same point and an ordinary 95% t interval with finite population correction.

| Method | Absolute bias (pp) | RMSE (pp) | Full width (pp) | Mean coverage (%) | Minimum (%) |
|---|---:|---:|---:|---:|---:|
| balanced | 1.717765 | 1.717825 | 1.23250 | 0.000 | 0.000 |
| mean_t | 0.000037 | 0.020962 | 0.08526 | 94.634 | 94.539 |
| auto | 0.000037 | 0.020962 | 0.11118 | 99.000 | 98.581 |

Compared with balanced, RMSE dropped by 98.78% and width by 90.98%. Both mean methods give the same point errors. The shorter t intervals missed 95% in all eight natural cells. At about 99% average coverage the selected interval remains conservative.

For every assignment the [bounds](../../results/drift48/bounds.csv) put the stopping SE below 0.05740 pp and the reservation SE below 0.04915 pp. Every run stops at 24 and takes the mean. The other 16 stop cells are unreachable. The M3 point is therefore an unbiased simple random sample mean without replacement. Its exact RMSE ranges from 0.01772 to 0.02307 pp. The measured biases include finite simulation noise.

Each replay used two streams of 50,000 per window. Sharing the four targets produced 800,000 scores from 200,000 assignments. The stop-specific analysis used 6,000 separate conditional draws in each of six rare cells and 100,000 ordinary draws in each of two cells. Do not add these counts to the natural table. Fresh assignments gave mean absolute bias 0.000026 pp, RMSE 0.020924 pp and width 0.11116 pp. At 24, minimum coverage and minimum adjusted one-sided Wilson bound were 98.581% and 98.152% originally, then 98.629% and 98.209%. All [32 paired comparisons](../../results/drift48/paired.csv) supported both error reductions. This uncertainty describes assignments of the fixed panel.

[Measurement demand](../../results/drift48/cost.csv) stayed unchanged. The 24-board decision used 28.5 boards on average and at most 36 including reservations. Against fixed46, average reads fell from 338.00 to 256.50 and starts from 657.65 to 413.25 on the original streams. The 37.16% reduction describes scheduled starts. Monetary savings at equal accuracy are unverified.

## Earlier results and simulated distributions

The [888 AuthentiMem and 2,664 XMC conditions](../../results/drift48/history.csv) use recorded data. The last two columns refer to the [numerical follow-up](../../results/drift48/follow.csv).

| Stop | AuthentiMem min (%) | XMC min (%) | Simulated cells | Simulated min (%) |
|---|---:|---:|---:|---:|
| 24 | 97.000 | 95.996 | 45 | 96.570 |
| 36 | 96.985 | 95.778 | 6 | 98.865 |
| 48 | 96.765 | 95.803 | 4 | 99.240 |

For both windows of 37 AuthentiMem compositions, [29.60 million ordinary and 2.22 million rare decisions](../../results/drift48/routing.csv) gave zero switches. The minimum block statistic of 0.205898 pp narrowly exceeded the threshold. We knew this minimum during follow-up design. Unchanged assignments retain their archived scores and costs. XMC keeps its previous route and tables.

The [initial gate](../../results/drift48/stress.csv) depended on the reservation size. With dispersion compressed to SD 0.50 pp, 8,704 of 20,000 assignments at target 0.5 pp kept the correction. Coverage fell to 54.775%. On a flat frame with one board raised by 10 pp, missing it displaced the reference by 0.06494 pp, more than the 0.05 pp floor. Some stop cells had zero coverage.

We fixed the follow-up and used new assignments. Synthetic noise at one reading position preserved the board means while exercising all three stopping sizes. Two 36-board cells with only 15 and 305 ordinary draws reached 99.5% and 99.6% in separate conditional samples of 3,000 each. The 55 lower bounds use within-scenario adjustments. There is no simultaneous guarantee across all scenarios.

**Trade-offs remain.** All 48 natural cells improved both errors and width against balanced. In the two rare conditional cells, RMSE increased from 0.04865 to 0.10988 pp and from 0.05014 to 0.10258 pp. Absolute bias also increased. Four stop cells with an exceptional device got wider. Mean width across the synthetic natural cells was 0.25925 pp for the initial switch, 0.28939 pp for the follow-up and 1.22178 pp for balanced. Independent validation still requires new devices.

## Reproduction

Read reports and generate schedules with the standard library. Live inputs use the [existing format](range48.md) with --scope external. The stress table labels the initial rule auto. The follow table calls it initial and labels the live follow-up auto. Both give identical results on M3.

```sh
python3 -BS src/drift48.py --phase original
python3 -BS src/drift48.py --phase repeat --view cells --stop 24 --method auto
python3 -BS src/drift48.py --view history
python3 -BS src/drift48.py --view follow --method auto --kind conditional
python3 -BS src/drift48.py --schedule --total 154 --target-rmse 0.2 --seed 43 --format json
python3 -BS src/drift48.py --scope external --input examples/center48.json --total 345 --target-rmse 0.5 --stop 24 --format json
```

See the [M3 report](m3_48.md) and [external study](range48.md) for input preparation. Replace raw/m3 with the archive folder. Recomputing the tables requires the research dependencies and a C++17 compiler.

```sh
python3 src/drift48_history.py --data raw/authentimem/data.mat --workers 4
python3 src/drift48_study.py --m3 raw/m3 --auth raw/authentimem/data.mat
python3 src/drift48_follow.py --m3 raw/m3 --auth raw/authentimem/data.mat
python3 -m unittest discover -s tests -p 'test_drift48.py'
```
