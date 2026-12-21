# Why a rare stop at 36 boards changed the estimate

[Korean edition](../ko/selective48.md) · [Plan and amendment](validation/SELECTIVE48_PLAN.md) · [Earlier switch](drift48.md) · [CLI](../../src/selective48.py) · [Results](../../results/selective48/)

**The first precision check selected unusually variable samples.** At a target of 0.2 pp, the two simulated low-dispersion windows reached 36 boards mostly when a high-scoring board occurred early. Adjusting its weight reduced mean absolute bias by 94.77%, RMSE by 62.59% and full interval width by 33.09% against drift48 on fresh assignments. All three measures here average the two conditional results equally. Neither the schedule nor the number of reads changed.

## How the selection happened

The two windows use the same 345 AuthentiMem boards. We compressed each window about its own mean to a between-board SD of 0.50 percentage points (pp). Each board's score averages 36 pairs of nine records. Stopping uses scores from the assigned triples. To stop at 36, the first 24 triple scores must have sample SD above 0.97980 pp, then the first 36 must have SD at most 1.20 pp. Large early deviations make the first check fail. A milder next 12 can restore precision.

In the [original replay](../../results/selective48/diagnosis.csv) the highest-scoring board was among the first 24 in **95.57% and 100%** of the selected draws. Unconditionally its chance was 24/345 or 6.96%. The first 24 full scores averaged 0.136671 and 0.111080 pp above the reference. The last 12 averaged 0.011559 and 0.008761 pp below it. The resulting mean biases were +0.087261 and +0.071133 pp. The old switch chose the mean in 2,803 and 3,000 of 3,000 draws. Relative to balanced, increased squared bias explains 67.38% and 62.13% of the MSE increase. Increased variance accounts for the rest.

## What changed

Only the eligible low-dispersion 0.2 pp stop at 36 changes the point estimate. Check whether one or two influential early observations explain failure at 24. Give each flagged board weight 1/N and spread the rest over the other measured boards. This approximates near-certain inclusion and keeps every board. The rule uses observed values and frame size. The frame mean and the identity of the highest board are used only for diagnosis and scoring.

The mean and balanced errors had correlations of −0.525 and −0.726. Allow up to half of the balanced correction when its estimate agrees with the reweighted center, tapering to zero for large gaps. Intervals remain centered on the reweighted estimate. The multiplier for nonconstant mean and reweighted routes fell from 2.58 to 2.4 with a 0.05 pp minimum radius. Constant samples retain the previous protection. See [Methods](../../METHODS.md) for the decision rule and the historical threshold.

## Matched results on fresh assignments

| Records | Method | Absolute bias (pp) | RMSE (pp) | Width (pp) | Coverage |
|---|---|---:|---:|---:|---:|
| 02–10 | drift48 | 0.079271 | 0.106552 | 0.591601 | 99.50% |
| 02–10 | selective48 | 0.005626 | 0.038410 | 0.397111 | 98.30% |
| 11–19 | drift48 | 0.073652 | 0.105534 | 0.546047 | 99.27% |
| 11–19 | selective48 | 0.002371 | 0.040938 | 0.364063 | 97.40% |

Mean coverage fell from 99.38% to 97.85%, reducing excess above 95% by 1.53 pp. The two new signed biases are negative. [Paired comparisons](../../results/selective48/paired.csv) support reductions in both errors against drift48 for both windows in each of the three assignment streams. With reweighting alone, RMSE was 0.076313 and 0.077575 pp. Keeping the old interval center and only shrinking the radius yielded 95.03% and **92.43%** coverage. Moving the center alone with the old radius gave 100% and 99.90%.

We ran 20,000 ordinary assignments for each of 12 scenarios with four targets. Only 12 and 280 reached the two rare stops in the fresh run. Their raw coverage was **11/12 (91.67%) and 271/280 (96.79%)**. For each window we separately retained 3,000 assignments that reached 36, from 4,882,675 and 195,027 proposals. The table above uses these conditional samples. They never enter ordinary stopping frequencies or costs. A cell with fewer than 3,000 draws does not count as a pass.

| Stop | Supported cells | Lowest coverage | Mean absolute bias (pp) | Mean RMSE (pp) | Mean width (pp) |
|---:|---:|---:|---:|---:|---:|
| 24 | 45 | 95.960% | 0.005395 | 0.049148 | 0.271136 |
| 36 | 6 | 97.400% | 0.140493 | 0.156221 | 0.882548 |
| 48 | 4 | 99.055% | 0.095838 | 0.105353 | 0.575973 |

Across 55 supported stops, two improved both errors and 53 tied drift48. Width fell in 50 and tied in five. Mean absolute bias went from 0.029346 to 0.026711 pp, RMSE from 0.067330 to 0.064917 pp and width from 0.385918 to 0.360005 pp. Mean coverage went from 98.930% to 98.565%. Minimum observed coverage was 96.04%, 95.81% and 95.96% in the original, repeat and fresh streams. The corresponding minimum one-sided Wilson lower bounds adjusted across the 55 stops per stream were 95.587%, 95.345% and 95.503%. These quantify Monte Carlo uncertainty within each replay. They do not establish 95% coverage on new chips.

## Trade-offs and scope

- **Natural stopping.** In each stream, two of 48 ordinary cases had higher absolute bias than drift48. In the fresh run the average rose from 0.000340 to 0.000362 pp. RMSE fell from 0.051994 to 0.051979 pp and width from 0.288316 to 0.275088 pp. In the later window the contribution at 24 stayed at −0.001867 pp. The [contribution at 36](../../results/selective48/marginal.csv) changed from +0.000919 to −0.000067 pp, removing the previous cancellation. Natural bias should be judged using ordinary frequencies.
- **Older balanced baseline.** In the first window, absolute bias rose from 0.002502 to 0.006331 pp on repeat and from 0.003125 to 0.005626 pp on fresh assignments. No supported stop had higher RMSE than balanced. Three stop cells were wider. Balanced missed 95% in 26 of 55 per stream.
- **Sensitivity.** [Ten transformations](../../results/selective48/transfer.csv) per later stream reused the same selected draws after verifying the stop. All cleared 95% and reduced absolute bias against drift48. Nine reduced RMSE. Shifting the later window by −0.2 pp increased RMSE from 0.103082 to 0.108871 pp on repeat and from 0.105534 to 0.110713 pp on fresh draws. The older correction is sensitive to the level of the scores.
- **Development history.** The [first rule](../../results/selective48/first/) cleared 95% empirically but its repeat simultaneous minimum lower bound was 94.889%. Reflecting the first window gave RMSE of 0.656606 pp. We froze the amendment before scoring the fresh assignments. All streams use the same devices. The historical eligibility threshold also depends on the archive.

## Budget and earlier results

The [48-board cap](../../results/selective48/cost.csv) includes reserved devices. Each rare case uses the same 36 boards and 324 records. M3 has 154 boards and reaches only the 24-board stop. On repeat, its eight reachable cells had a minimum coverage of 98.27%. Natural mean width fell from 0.111155 to 0.106605 pp at unchanged point estimates. Mean paid boards were 28.5 with a peak of 36. The [invoice](../../results/selective48/bills.csv) retains 413.25 starts versus 657.66 for fixed46 on repeat, a 37.16% reduction in modeled starts. Equal accuracy at the two costs has not been shown.

For [historical results](../../results/selective48/history.csv), we checked archived routing minima for 31.82 million AuthentiMem assignments and retained the XMC path. This carries forward 888 and 2,664 stop results without recomputing the full archives. Their lowest coverages were 96.765% and 95.778%.

## Reproduction

The tables and live calculator work offline with the standard library. Use the [existing input format](range48.md).

```sh
python3 -BS src/selective48.py --phase fresh
python3 -BS src/selective48.py --view cells --phase fresh --kind conditional
python3 -BS src/selective48.py --view marginal --phase fresh
python3 -BS src/selective48.py --view transfer --phase fresh --method selective48
python3 -BS src/selective48.py --view summary --group stops
python3 -BS src/selective48.py --first --phase repeat --group stops
python3 -BS src/selective48.py --scope external --input examples/center48.json --total 345 --target-rmse 0.5 --stop 24 --format json
```

To rebuild from local measurements, follow [M3 preparation](m3_48.md) and [AuthentiMem preparation](range48.md). Rebuilding needs the research dependencies and the checked-in drift48 tables. Commit `e3432bd` contains the first implementation and its archived results.

```sh
python3 src/selective48_study.py --m3 raw/m3 --auth raw/authentimem/data.mat
python3 -m unittest discover -s tests -p 'test_selective48.py'
```
