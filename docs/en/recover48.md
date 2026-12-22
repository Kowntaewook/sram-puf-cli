# Protecting sparse samples and recovering lower-limit misses

[Korean edition](../ko/recover48.md) · [Protocol](validation/RECOVER48_PLAN.md) · [Equations](../../METHODS.md) · [Tables](../../results/recover48/)

**The new interval recovered 62,725 of the 62,726 earlier lower misses.** On fresh assignments, the 48-board sparse coverage rate rose from 83.42% to 99.90%. The mean interval was 20.86% narrower. Recall rose from 23.93% to 33.78% and precision from 57.27% to 65.36%. The tradeoff was higher overcoverage. The 48-board average reached 99.50% against a 95% target.

## Two different sources of error

The reference is the finite-frame average of the per-board mismatch scores across all 36 pairs of nine records. A lower miss means the estimated lower endpoint exceeded this reference. A sparse draw means at most one of the highest-scoring 5% of boards, rounded up, was observed. This label uses full scores after prediction and includes silent draws. At 48 boards, all sparse cases here are in mix57.

In [stream 8](recall48.md), the 62,726 lower misses were assignments covered by duet48 and lost by recall48 after it cut the lower margin by 32%. Only five were sparse. The 160 cells that widened in an earlier study and the other 432 show why fixing that cut alone cannot address the sparse misses. These are [matched counts](../../results/recover48/losses.csv) over 23,680,000 paid assignments.

| Cohort | New lower misses | Sparse draws | Sparse lower misses | Sparse upper misses | Old sparse coverage (%) | New sparse coverage (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| wider160 | 62,479 | 181,225 | 5 | 219 | 99.8764 | 99.9967 |
| other432 | 247 | 336,591 | 0 | 86,518 | 74.2958 | 99.8292 |
| all | 62,726 | 517,816 | 5 | 86,737 | 83.2485 | 99.8878 |

We recomputed scores using all nine readings on the same measured boards and kept their original weights. Among the lower losses, board selection raised the estimate by 0.09644 pp on average. Short readings added 0.04995 pp. Both effects pushed upwards in 55,797 cases. The higher lower endpoint then excluded the reference.

The direction reversed among the 86,742 sparse misses. Board selection depressed the mean by 0.29377 pp and short readings by a further 0.06816 pp on average. Both effects pointed down in 76,682 cases. In 38,288 cases the board-selection component alone exceeded the original upper margin. These comparisons hold the selected devices fixed and describe these missed draws only.

Of 86,742 sparse misses, the old alert had identified 40,949. Even if every one of these had been recovered, coverage would reach only 91.16%. The remaining 45,793 silent misses explain why the interval needs protection below the alert threshold.

## What changed

- A regression model estimates the signed error in standard-error units. It changes only the interval margins. Where the old 32% cut applied and the model predicts an overestimate or zero error, the left margin is at least as large as in duet48.
- A separate classifier scores sparse-selection risk. A score of 0.02 activates extra upper protection. At 0.50 the CLI also issues an alert. These are decision thresholds on an empirical score. They have no calibrated probability interpretation.
- Both models use the current measured scores, groups, full reservation and record positions. The [offline fit](../../src/recover48_fit.py) used historical labels. The old rule remains active when group statistics are unavailable or the relative spread is outside the fitted range. No extra readings are requested.

We fixed the [predictor](../../validation/recover48.json) before stream 9. Its 528,000 development draws use 24 original windows for each of legacy51 and mix57. At 30 boards the 48,000 training assignments use key 30. The evaluation reuses the decision-24 event with key 24. The other 480,000 training assignments overlap the stream 8 replay. Stream 8 is diagnostic. The same fitted file was reproduced byte for byte.

## Fresh assignments

Each reachable conditional event uses 40,000 draws. The same event shares samples between the stopping decision and paid count. At a target of 0.2 pp the paid 36 event combines earlier decisions. We count alerts and paired losses in the paid view once.

### Observed coverage and adjusted uncertainty

The first three numeric columns cover all frames. The remaining columns cover the true sparse subset in eligible mixed frames. The sparse count is the number of nonempty cells. The two pooled rates weight sparse draws equally. Minima are taken across cells. Lower bounds are one-sided Bonferroni-adjusted Wilson limits, retaining the full planned family. The last column counts sparse bounds below 95%.

| View | Boards | All cells | Min (%) | Bound (%) | Sparse cells | Old pooled (%) | New pooled (%) | Sparse min (%) | Sparse bound (%) | Below |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stops | 24 | 604 | 96.1275 | 95.8208 | 596 | 98.3890 | 99.4743 | 96.5891 | 96.1398 | 0 |
| stops | 36 | 593 | 97.1950 | 96.9498 | 593 | 96.1149 | 99.8744 | 97.0664 | 96.4126 | 0 |
| stops | 48 | 592 | 97.3200 | 96.9760 | 296 | 83.4226 | 99.8965 | 98.7078 | 96.8185 | 0 |
| paid | 24 | 302 | 96.1275 | 95.8208 | 298 | 99.2193 | 99.5128 | 97.2274 | 96.8883 | 0 |
| paid | 30 | 151 | 96.4700 | 96.1761 | 149 | 97.7179 | 99.0636 | 96.5891 | 96.1398 | 0 |
| paid | 36 | 595 | 96.4975 | 96.2046 | 593 | 96.1221 | 99.8740 | 96.7139 | 96.1518 | 0 |
| paid | 48 | 592 | 97.3200 | 96.9760 | 296 | 83.4226 | 99.8965 | 98.7078 | 96.8185 | 0 |

All 1,789 reachable stop cells and 1,640 paid cells cleared 95% for observed coverage and the adjusted lower bound. The lowest bound was 95.8208%. All 1,485 nonempty sparse stop cells and 1,336 nonempty sparse paid cells cleared both thresholds. The 296 legacy51 cells at 48 in each view have no sparse events and no rate. The minimum natural coverage was 96.18% across 752 cells. Stop and paid counts overlap and should not be added.

### Precision and recall

[Detector results](../../results/recover48/detector.csv) compare recall48 and recover48 on the same draws. The last column is the percentage using the fitted rule.

| Frame | Paid | Old recall (%) | New recall (%) | Old precision (%) | New precision (%) | Old false positive rate (%) | New false positive rate (%) | Fitted (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| all | 24 | 51.98 | 86.44 | 85.86 | 97.44 | 13.84 | 3.67 | 99.33 |
| all | 30 | 49.97 | 80.92 | 71.69 | 96.66 | 16.13 | 2.29 | 99.33 |
| all | 36 | 51.65 | 70.37 | 46.54 | 86.18 | 20.42 | 3.88 | 99.83 |
| all | 48 | 23.93 | 33.78 | 57.27 | 65.36 | 0.40 | 0.40 | 100.00 |
| mix57 | 48 | 23.93 | 33.78 | 57.27 | 65.36 | 0.82 | 0.82 | 100.00 |
| all | all | 50.66 | 78.05 | 63.45 | 92.72 | 9.98 | 2.10 | 99.75 |

At 48 boards, detections increased from 123,726 to 174,638 among 516,974 sparse draws. False alerts also increased from 92,302 to 92,552, despite better precision. The rounded false positive rates mask this increase. There were no 48-board alerts in legacy51. At 48, the 2,145,733 upper adjustments included 1,878,543 below the alert threshold. Four paid mix66 cells retained recall48.

### What each change contributed at 48

The [controls](../../results/recover48/cohorts.csv) remove extra upper protection, restrict it to alerts, or remove the lower floor. The last three columns describe only the true sparse draws. The final count is based on observed coverage.

| Method | Width (pp) | Coverage (%) | Min (%) | Sparse pooled (%) | Sparse min (%) | Sparse cells below 95% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| duet48 | 0.53024 | 98.0371 | 96.2950 | 80.2824 | 56.5195 | 239 |
| recall48 | 0.51420 | 97.9632 | 96.3525 | 83.4226 | 57.4658 | 216 |
| no_buffer | 0.38535 | 99.3532 | 97.3200 | 96.7633 | 90.4300 | 109 |
| alarm_buffer | 0.38778 | 99.3791 | 97.3200 | 97.6771 | 92.1634 | 35 |
| no_floor | 0.39630 | 99.4966 | 97.3200 | 99.8965 | 98.7078 | 0 |
| recover48 | 0.40694 | 99.5042 | 97.3200 | 99.8965 | 98.7078 | 0 |

Restricting upper protection to alerts would leave 35 sparse cells below 95%, even though the pooled rate was 97.68%. The lower threshold restored another 11,474 sparse draws. The lower floor added 1,805 hits overall, including 1,585 of the historical-type lower misses on the new stream. It made no difference to sparse coverage at 48.

The first three counts below follow only the previous lower misses. The remaining counts compare recover48 directly with recall48. Sparse gains and lower recoveries are included in total gains and can overlap.

| Stream | Prior lower loss | Recovered without floor | Recovered | Sparse gains | Sparse losses | All gains | New lower losses | New upper losses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 62,726 | 61,210 | 62,725 | 86,222 | 61 | 421,107 | 1,248 | 54,097 |
| 9 | 62,781 | 61,195 | 62,780 | 85,217 | 51 | 420,308 | 1,219 | 54,175 |

The one unrecovered lower loss in each stream was in mix57, window `early_with_last`. The targets were 0.5 pp and 0.4 pp for streams 8 and 9. The estimates exceeded the reference by about 0.14 pp but the model predicted positive reference-minus-estimate residuals of 0.142 and 0.067 standard errors. That disabled the floor. In the new comparison, 55,394 newly missed draws included 54,175 upper misses. The net coverage change was +1.5410 pp with a paired randomization standard error of 0.0029 pp.

### Measurement budget and point estimates

[Costs](../../results/recover48/savings.csv) use 20,000 ordinary draws per target. The last three columns refer to the original raw windows under natural stopping. The fixed-48 schedule with the same reservations averages 315 records. Point errors and widths are equal-cell averages for all paid windows.

| Frame | Cells | Common RMSE (pp) | Old width (pp) | New width (pp) | Boards | Records | Saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.19469 | 0.77818 | 0.49002 | 34.96 | 275.89 | 12.42 |
| mix57 | 814 | 0.20613 | 0.80089 | 0.56809 | 34.91 | 275.72 | 12.47 |
| mix66 | 4 | 0.04387 | 0.20680 | 0.20680 | 28.50 | 256.50 | 18.57 |
| m3 | 8 | 0.02202 | 0.09940 | 0.09940 | 28.50 | 256.50 | 18.57 |

All 1,504 billing pairs and 8,362 reachable evaluation pairs matched on costs and point errors across streams 8 and 9. Peak use was 48. On the new stream, 1,628 of 1,632 mixed paid cells narrowed and four stayed unchanged. The mean fell from 0.78811 to 0.52826 pp (32.97%). All 592 cells narrowed at 48. Mixed natural width fell 37.49%. The 48-board mean excess above target increased from 2.9632 to 4.5042 pp, with 518 cells at or above 99% versus 64 previously.

### What can transfer?

[Comparison at 48](../../results/recover48/transfer.csv) separates original and additional windows. The last two columns use sparse draws.

| Windows | Method | Cells | Precision (%) | Recall (%) | Width (pp) | Pooled (%) | Min (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| additional | recall48 | 400 | 62.78 | 22.53 | 0.53702 | 78.7900 | 57.4658 |
| additional | recover48 | 400 | 62.96 | 25.98 | 0.42671 | 99.8555 | 98.7078 |
| original | recall48 | 192 | 50.53 | 26.43 | 0.46665 | 91.6978 | 65.3455 |
| original | recover48 | 192 | 67.88 | 47.71 | 0.36575 | 99.9698 | 99.6719 |

The precision gain was 17.35 percentage points in the original windows and only 0.19 in the additional windows, computed before rounding. All 50 additional windows were excluded from fitting but inspected during development. They reuse the same devices. The number of missing devices can indirectly identify frame composition. The result supports a narrower empirical interval on these frames. Neither coverage on new hardware nor a universal 95% guarantee follows from it.

## CLI and reproduction

The calculator and table views need only the Python standard library. Use aligned positions and the [existing measurement format](gate48.md). The pilot scores are examples. Supply `--input measured.json` instead of the schedule and pilot options for a completed survey. A null `risk_score` indicates fallback.

```sh
python3 src/recover48.py --view changes --repeat 9 --source mixed --group paid
python3 src/recover48.py --view sparse --repeat 9 --group paid --stop 48 --source all
python3 src/recover48.py --view detector --repeat 9 --source mix57 --boards 48 --format json
python3 src/recover48.py --view losses --repeat 8 --cohort wider160 --source all --format json
python3 src/recover48.py --view transfer --repeat 9 --source all --boards 48
python3 src/recover48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3
python3 src/recover48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3 --pilot 5 9 5
```

The [offline environment](../../requirements-recover48.txt) uses Python 3.12. Full replay requires the original inputs. We added `--cache` to the fit and batch commands for verified measurement matrices. Choose an unused path for the refit. The audit and tests work with the distributed tables alone.

```sh
shasum -a 256 -c validation/recover48.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 src/recover48_fit.py --workers 2 --output refit.json
cmp validation/recover48.json refit.json
python3 src/recover48_batch.py --workers 9
python3 src/recover48_audit.py
python3 -m unittest discover -s tests -p test_recover48.py
```
