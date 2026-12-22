# Improving 48-board recall and tracing upper-limit misses

[Korean edition](../ko/recall48.md) · [Protocol](validation/RECALL48_PLAN.md) · [Methods](../../METHODS.md) · [Tables](../../results/recall48/)

**At 48 boards, recall rose from 5.22% to 23.97% and intervals narrowed by 3.03% on average.** On fresh assignments of the same devices, the lowest observed coverage across stopping decisions was 96.175%. The maximum stayed at 48 and neither cost nor RMSE changed. Precision fell from 71.91% to 57.20%. Coverage in a separate check restricted to sparse draws was 83.25%.

## Why the old interval missed the upper side

The reference is the mean over the finite set of devices and all 36 pairs of nine records per device. An upper miss means the reference exceeded the upper limit. An alert concerns an entirely different event. At most one of the three highest scoring devices was sampled. We determine that label from full scores only after prediction. A missed alert can still have a covering interval.

We replayed the [previous experiment](duet48.md) on the same 23,680,000 assignments. Of 38,038 cases covered by gate48 and missed by duet48, 37,894 were upper misses and 144 were lower misses. All 37,894 upper losses followed the same 25% cut. Their standardized median was at least 0.10, their record peak was below 0.15 and fewer than 75% of fully measured boards agreed on the sign. Only 10,906 were sparse. Even though 24,299 generated a raw trigger, none received an alert. The old alert required a peak of at least 0.20. Those two branches could never overlap.

[Stream 7 rejection counts](../../results/recall48/losses.csv) use one reason per sparse draw, in order. The raw trigger requires the standardized runner-up to be at most 1.5, the standardized median above 0.2 and the variance ratio below 0.8. It is followed by group share of at least 55% and record peak of at least 0.20. The last two columns concern interval losses and can overlap the detector columns.

| Fixed cohort | Sparse | Failed raw trigger | Failed share | Failed peak | Detected | Upper misses | Also sparse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| wider160 | 181,361 | 8,836 | 81,075 | 91,433 | 17 | 18,938 | 7,155 |
| other432 | 336,152 | 243,666 | 48,582 | 17,133 | 26,771 | 18,956 | 3,751 |
| all | 517,513 | 252,502 | 129,657 | 108,566 | 26,788 | 37,894 | 10,906 |

Only 17 of 181,361 sparse cases were detected in the historical 160 cells. These cells were selected because gate48 was wider than upper48 in stream 6. The 432 others complete the comparison. Of all upper losses, 14,378 occurred in legacy51, where sparse draws were impossible. There the allocation omits (1, 0, 1, 1) devices by group. In 72 windows the top three were in group 4, and in two windows one was in the fully measured group 2 and two were in group 4. Thus only one top device could be absent. Coverage can still fail because other devices are missing and some scores use three records.

## Changes at 48 paid boards

1. Find the group with the largest observed variance. Require room for at least two omissions in that group. Keep the old alert within this gate, or flag a low second score or a low group mean. Standardize scores across all 48 measurements. The cutoffs are 0.40 for the runner-up and −0.95 for the mean. The new alert adds 5% of the visible upper margin even when the raw trigger was silent.
2. Remove the 25% upper cut in the high-median region. Use a lower cut of 32% when the median is at least 0.10 and the variance ratio is below 0.70. Keep the previous lower cut elsewhere. Allow the low-median upper cut to reach 35%. The [equations](../../METHODS.md) specify the alignment and clipping rules.

The predictor reads measured scores, group sizes and aligned record positions. It does not use the identity of the data source, the window or the missing ranks. We froze parameters on previous assignments, corrected one floating-point boundary before writing results, and reran all draws. The [locked files](../../validation/recall48.sha256) identify the comparison.

## Fresh assignments

Each of the 592 mixed paid 48 cells contributes 40,000 draws. We count the paid view once. The 48 decision and the 48 bill identify the same assignments. The labels before and applied denote duet48 and recall48.

| Frame | Policy | True alerts | Missed alerts | False alerts | Recall (%) | Precision (%) | False positive rate (%) | F1 (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| all | before | 27,032 | 490,784 | 10,561 | 5.22 | 71.91 | 0.046 | 9.73 |
| all | applied | 124,110 | 393,706 | 92,863 | 23.97 | 57.20 | 0.401 | 33.78 |
| mix57 | before | 27,032 | 490,784 | 9,843 | 5.22 | 73.31 | 0.087 | 9.75 |
| mix57 | applied | 124,110 | 393,706 | 92,863 | 23.97 | 57.20 | 0.820 | 33.78 |
| legacy51 | before | 0 | 0 | 718 | — | 0.00 | 0.006 | 0.00 |
| legacy51 | applied | 0 | 0 | 0 | — | — | 0.000 | — |

The original 5.18% is 26,788 of 517,513 in stream 7. On that exact replay the candidate detected 124,032 (23.97%). On fresh assignments the runner-up branch added 84,418 true detections, and the low-mean branch added a further 12,661. The group gate removed 719 old alerts, including one true detection. In wider160 the old recall rounds to 0.00% because it found just 7 out of 181,225. Recall is undefined in legacy51. The new rule issues no alerts there, so new precision is also undefined. Precision and recall measure detection of sparse selection.

### Which change restored coverage?

[Historical losses and new losses](../../results/recall48/losses.csv) have different baselines. The first four counts track gate48 hits lost by duet48 and their recovery under recall48. The last four compare recall48 with duet48 directly. Recoveries are included in total gains.

| Stream | Prior upper | Recovered | Prior lower | Recovered | All gains | New upper losses | New lower losses | Net hits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 37,894 | 37,894 | 144 | 0 | 45,635 | 0 | 62,345 | -16,710 |
| 8 | 37,694 | 37,694 | 132 | 0 | 45,413 | 0 | 62,726 | -17,313 |

[Paired comparison](../../results/recall48/cohorts.csv) in stream 8. The alert change includes activation and extension size. The cuts change both sides. Each row averages cells equally.

| Method | Width (pp) | Coverage (%) | Minimum (%) | Minimum adjusted lower bound (%) |
| --- | ---: | ---: | ---: | ---: |
| duet48 | 0.530233 | 98.0315 | 96.3800 | 95.9857 |
| alert_only | 0.530378 | 98.0779 | 96.3800 | 95.9857 |
| trim_only | 0.514040 | 97.9258 | 96.3800 | 95.9857 |
| recall48 | 0.514185 | 97.9584 | 96.3800 | 95.9857 |

In stream 7 changing only the alert restored 3,712 of the 37,894 upper losses. Changing only the cuts restored all 37,894. The earlier 144 lower misses remain. In stream 8 the new alert contributed 7,719 more hits after the cut change. The full comparison gained 45,413 upper cases but lost 62,726 lower cases, all on the stronger lower cut. Of those, 62,479 came from wider160 and five were sparse. The overall coverage change was −0.07311 pp with a paired assignment standard error of 0.00139 pp. The error describes randomization within these fixed frames only.

| Cohort | Old width (pp) | New width (pp) | Old coverage (%) | New coverage (%) | Narrower | Wider | Old recall (%) | New recall (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| wider160 | 0.38999 | 0.38034 | 99.5019 | 98.8251 | 116 | 44 | 0.00 | 20.34 |
| other432 | 0.58218 | 0.56376 | 97.4870 | 97.6374 | 432 | 0 | 8.03 | 25.92 |
| all | 0.53023 | 0.51418 | 98.0315 | 97.9584 | 548 | 44 | 5.22 | 23.97 |

At 48 the average excess above 95% fell from 3.0315 to 2.9584 pp. Cells at or above 99% fell from 150 to 64. The 432 other cells had slightly higher coverage. In 44 cells the restored upper margin and alert increment outweighed the cuts. Of these, 41 were mix57 and 39 had targets of 0.2 or 0.3 pp. Across all 1,632 mixed paid cells, mean width went from 0.79389 to 0.78807 pp, with excess moving from 3.0686 to 3.0420 pp. In 596 mixed natural cells mean width went from 0.85497 to 0.84984 pp.

### What if upper scores are actually missing?

The [supplementary analysis](../../results/recall48/tail.csv) repeats the mix57 draws after the design was frozen. It compares exact and simulated sparse probabilities and pools coverage among sparse draws. The last column restricts the new interval to sparse cases without a new alert. This check uses full ranks for evaluation only.

| Stream | Exact rate (%) | Drawn rate (%) | duet48 (%) | trim_only (%) | recall48 (%) | Unflagged sparse (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 4.3657 | 4.3709 | 80.1765 | 82.2828 | 83.3386 | 88.4526 |
| 8 | 4.3657 | 4.3734 | 80.1126 | 82.1846 | 83.2485 | 88.3687 |

Within sparse draws, coverage improved from 80.11% to 83.25%. Among true alerts it rose from 56.80% to 67.01%. In the false-alert group it also rose, from 85.33% to 90.37%. These groups are defined by the new alert on the same draw. The alert concentrates on difficult cases. Comparing the flagged and quiet groups directly would confound risk with the intervention. **The 95% stopping-count criterion does not extend to the sparse subset.**

### Coverage by count and measurement budget

[Fresh comparison](../../results/recall48/summary.csv) across all frames. A reservation can make the paid count larger than the stopping decision. Thirty appears only in billing. Each minimum is computed separately. Bounds are one-sided Wilson limits with the prespecified Bonferroni adjustment.

| Boards | Stop cells | Min (%) | Lower (%) | Paid cells | Min (%) | Lower (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 604 | 96.1750 | 95.8700 | 302 | 96.1750 | 95.8700 |
| 30 | — | — | — | 151 | 96.2075 | 95.9037 |
| 36 | 593 | 96.6150 | 96.2325 | 595 | 96.3225 | 95.9253 |
| 48 | 592 | 96.3800 | 95.9857 | 592 | 96.3800 | 95.9857 |

All 1,789 reachable stop cells and 1,640 paid cells cleared 95% for observed coverage and adjusted lower bounds. In the 752 natural cells the minima were 96.1550% and 95.8008%. In [streams 0–6](../../results/recall48/history.csv) we repeated all 3,344 reachable mixed 48-board events in both views. Minimum observed coverage was 96.2441% and the minimum adjusted lower bound was 95.0515%. The two views use the same assignments, with different family sizes in streams 0–3.

[Cost](../../results/recall48/savings.csv) uses 20,000 ordinary draws per target. Board and record means here use the original raw windows under natural stopping, with 315 records as the mean fixed-48 reference at the same reservations. Errors and widths average the paid cells across all windows.

| Frame | Cells | Shared RMSE (pp) | Old width (pp) | New width (pp) | Boards | Records | Records saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.19470 | 0.78446 | 0.77817 | 34.96 | 275.87 | 12.42 |
| mix57 | 814 | 0.20611 | 0.80620 | 0.80082 | 34.91 | 275.72 | 12.47 |
| mix66 | 4 | 0.04376 | 0.20657 | 0.20657 | 28.50 | 256.50 | 18.57 |
| m3 | 8 | 0.02198 | 0.09943 | 0.09943 | 28.50 | 256.50 | 18.57 |

The paired audit verifies all 1,504 cost pairs and 8,362 reachable evaluation pairs in streams 7 and 8. Measurements, estimates and RMSE stay the same. The cap remains 48 boards. Shared devices and overlapping windows limit the evidence to repeat sampling on these frames. Generalization to a new device family remains untested.

## CLI and reproduction

The table reader and live calculator need only the Python standard library. Pilot scores are illustrative.

```sh
python3 src/recall48.py --view summary --repeat 8 --source mixed --group paid --stop 48
python3 src/recall48.py --view summary --repeat 8 --source all --group stops --method recall48
python3 src/recall48.py --view changes --repeat 8 --source mixed --group paid
python3 src/recall48.py --view losses --repeat 7 --source all --cohort wider160 --format json
python3 src/recall48.py --view detector --repeat 8 --source mix57 --boards 48 --format json
python3 src/recall48.py --view savings --repeat 8 --method recall48 --phase raw
python3 src/recall48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3
python3 src/recall48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3 --pilot 5 9 5
```

Use the [existing input format](gate48.md) with `--input measured.json` in place of the schedule and pilot flags. Match record positions across fully observed devices. The output distinguishes the raw trigger, previous alert and active alert through `raw_alert`, `duet48_alert` and `upper_alert`.

Full replay needs the original inputs and numerical dependencies. We added `--cache` to both sampling commands for the verified pair matrices. The audit reads the published tables and needs no raw inputs.

```sh
shasum -a 256 -c validation/recall48.sha256
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/recall48_batch.py --workers 9
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/recall48_tail.py --workers 3
python3 src/recall48_audit.py
python3 -m unittest discover -s tests -p test_recall48.py
```
