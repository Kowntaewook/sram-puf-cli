# Detecting a sparse upper tail from the current sample

[Korean edition](../ko/upper48.md) · [Plan](validation/UPPER48_PLAN.md) · [Equations](../../METHODS.md) · [All results](../../results/upper48/)

**Mean interval width fell by 9.77% across mixed frames at unchanged cost and RMSE.** Minimum decision coverage on fresh draws was 96.14% with a minimum adjusted lower limit of 95.83%. Alert precision varied from 85.86% at 24 boards to 5.85% at 48.

## Why did two stop-24 events miss the threshold?

The [previous comparison](blend48.md) counted four rows from two events with identical decision and paid counts. Both used nine readings on each of 24 boards in stream 3 of the extra legacy51 windows. Excluding the pilots, the sampling fraction was 21/48, below 0.5. This disabled the previous protective margin. A one-sided adjusted lower limit of at least 95% required 5,764 hits in 6,000 trials.

| Window | Target (pp) | radius48 hits | After pool relief | blend48 hits | Shortfall | upper48 hits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| new_39 | 0.5 | 5812 | 5779 | 5757 | 7 | 5810 |
| new_40 | 0.4 | 5791 | 5763 | 5739 | 25 | 5808 |

Jointly relaxing the pooled variance and supplementary multiplier cost 33 and 28 hits. Further cuts lost 22 and 24 more. In the [retrospective diagnosis](../../results/upper48/diagnosis.csv), every one of the 203 and 219 upper endpoints below the reference came from samples missing all three highest-scoring entries. Conversely, 79 of the 82 lower endpoints above the reference occurred with all three present.

The flag caught all 422 prior upper misses. The final intervals recovered 157 hits and introduced 35 misses. Centering intervals of the same final length on the estimate yielded just 5,577 and 5,578 hits. These two cases informed development, so we assess new assignments separately.

## What can the observed sample tell us?

Subtract the current sample mean from each observed board score and divide by the sample standard deviation. The upper-tail flag requires three simultaneous conditions.

- The second largest standardized score is at most 1.5.
- The standardized median exceeds 0.2.
- The stratified variance term is below 80% of the pooled term.

The flag adds room at the upper end according to the unsampled fraction. The lower side drops the old protective margin and contracts according to observed shape and the presence of short measurements. The [coefficients](../../METHODS.md) are empirical. Insufficient group information or observing every board retains the previous method. This includes single-group M3 and both small sources in this study.

## The 2,240 previously wider rows

All [2,240 rows](../../results/upper48/widths.csv) where blend48 mean width exceeded radius48 came from legacy51. The same 817 stop-48 events appeared in both views, accounting for 1,634 rows. Count 36 contributed 250 rows, decision 24 contributed 86, and natural stopping contributed 270. All 86 of those stop-24 rows actually used 36 boards due to reservations.

Removing the old protective term reduced mean width in this cohort from 0.65488 to 0.64339 pp and brought all 2,240 rows down to or below radius48. Removing it across the remaining 13,065 rows increased adjusted misses there from 4 to 34. The earlier margin expanded both sides equally. With separate allowances, upper48 reduced mean width in the selected cohort **by 9.69% to 0.59142 pp** and mean coverage fell from 98.172% to 97.897%. We separate this outcome-selected cohort from fresh assignments.

[Across all comparisons](../../results/upper48/changes.csv), 18,654 of 19,486 reachable rows had lower mean width and 832 matched. No row had higher mean width. Individual draws can still expand on one side. The smallest historical adjusted lower limit was just 95.052%. [The earlier six rows and the two newer events](../../results/upper48/events.csv) cleared the threshold on both old and fresh draws. Both methods passed the two newer events on fresh draws.

## Detection on fresh assignments

[Stream 5 detection metrics](../../results/upper48/detector.csv) cover 65.28 million assignments in 1,632 paid cells on three mixed frames. Decision counts are excluded to avoid double counting. We rank the top 5% of entries by complete reference scores, giving three entries on frames of 51 and 57, and four on the frame of 66. An assignment is sparse if at most one of those entries is sampled. These ranks are used only after prediction.

| Paid count | Sparse (%) | Alert rate (%) | Precision (%) | Recall (%) | Prior upper misses flagged (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| all | 25.49 | 26.95 | 48.73 | 51.52 | 77.74 |
| 24 | 61.76 | 37.40 | 85.86 | 51.99 | 99.42 |
| 30 | 44.97 | 31.35 | 71.71 | 49.99 | 99.48 |
| 36 | 25.63 | 28.42 | 46.59 | 51.67 | 96.12 |
| 48 | 2.18 | 19.12 | 5.85 | 51.21 | 53.69 |

Precision is the fraction of alerts on genuinely sparse draws. Recall is the fraction of sparse draws flagged. At 24 boards, precision was 85.86% and the rule flagged 99.42% of prior upper misses. At 48 boards, only 2.18% of samples were sparse and precision was 5.85%. There were no sparse draws at paid 48 on legacy51, so recall there is undefined. A flag cannot establish that a particular unit is missing.

## Excess coverage and width

In the [mixed-frame paid comparisons](../../results/upper48/overall.csv), equal_width recenters the final length around the estimate. The no_alert control disables only changes triggered by the flag while retaining other adjustments. The last two columns count cells below 95%.

| Method | Cells | Mean width (pp) | Mean coverage (%) | Minimum (%) | Observed misses | Adjusted misses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| blend48 | 1632 | 0.93015 | 98.317 | 96.210 | 0 | 0 |
| equal_width | 1632 | 0.83926 | 96.418 | 93.248 | 367 | 575 |
| no_alert | 1632 | 0.85250 | 98.053 | 95.955 | 0 | 0 |
| upper48 | 1632 | 0.83926 | 98.174 | 96.310 | 0 | 0 |

Moving from blend48 to upper48 shortened mean width by **9.77%** and reduced excess above 95% from 3.317 to 3.174 pp. The change recovered 114,462 formerly missed draws and lost 207,481 formerly covered draws. All 1,632 fresh cells also passed with the alert disabled. Enabling it reduced width further and increased coverage by 0.121 pp relative to no_alert. At 48 boards specifically, enabling the flag rescued 2,508 draws and lost 6,984.

The following paid comparisons weight cells equally across all windows. Arrows run from blend48 to upper48.

| Frame | Cells | Mean width (pp) | Reduction (%) | Mean coverage (%) | Shared RMSE (pp) |
| --- | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.90550 → 0.82649 | 8.73 | 98.175 → 98.047 | 0.19467 |
| mix57 | 814 | 0.95824 → 0.85509 | 10.77 | 98.458 → 98.304 | 0.20611 |
| mix66 | 4 | 0.22986 → 0.21672 | 5.71 | 98.455 → 97.612 | 0.04362 |
| m3 | 8 | 0.09943 → 0.09943 | 0.00 | 96.380 → 96.380 | 0.02198 |

## Minimum coverage by count

[Cell results](../../results/upper48/cells.csv) for stream 5 give the following column minima (%) over 1,789 reachable decision cells and 1,640 paid cells. Count 30 arises only from reservations. Mix66 and M3 did not reach stop 48.

| Count | Decision cells | Observed | Adjusted lower | Paid cells | Observed | Adjusted lower |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 604 | 96.140 | 95.834 | 302 | 96.140 | 95.834 |
| 30 | — | — | — | 151 | 96.368 | 96.070 |
| 36 | 593 | 96.662 | 96.282 | 595 | 96.500 | 96.120 |
| 48 | 592 | 96.310 | 95.912 | 592 | 96.310 | 95.912 |

[Costs](../../results/upper48/savings.csv) use ordinary draws under natural stopping only. All 3,512 matched bills agreed across streams. Absolute bias and RMSE were unchanged per cell. In the original 20 windows of stream 5, legacy51 averaged 34.97 boards and 275.92 records, and mix57 averaged 34.90 boards and 275.69 records. Savings were 12.41% and 12.48% against 315 records on the fixed 48-board design. Mix66 and M3 each averaged 28.50 boards and 256.50 records, saving 18.57%.

## Scope and reproduction

[Coefficients and evaluation procedures](https://github.com/Kowntaewook/sram-puf-cli/commit/f26fd631dfa8b65e33faa9d65a1e7177e336d11d) were frozen before running the study. We reproduced streams 0–4 with their original samples and correction families. Stream 5 used 20,000 ordinary draws per target and window and 40,000 draws per reachable conditional event. Identical events share assignments across views. Paid 36 at target 0.2 pp draws separately from the union of the two early decisions in their natural proportions. For each source and method, stream 5 uses one-sided Wilson lower limits with Bonferroni correction over all planned windows, decisions and paid counts, including unreachable cells. Natural stopping is separate. All 299 frame-window combinations reuse existing hardware. Reduced randomization uncertainty cannot guarantee coverage on new devices.

Review found that the batch evaluation omitted alert controls on a complete census of 48 entries. We [retained the unmodified intervals](https://github.com/Kowntaewook/sram-puf-cli/commit/4bfdf1308fe9679079631db82fd841ed5b9cfba4) and added a regression test. Every frame using these controls here has over 48 entries and cannot reach that branch.

The table reader and live calculator use only the Python standard library. Pilot values are illustrative.

```sh
python3 src/upper48.py --view events
python3 src/upper48.py --view widths --group all
python3 src/upper48.py --view detector --source all --panel all
python3 src/upper48.py --view overall --repeat 5 --method upper48 --group stops --stop all
python3 src/upper48.py --view savings --repeat 5 --method upper48 --phase raw
python3 src/upper48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19
python3 src/upper48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19 --pilot 2 3 5
```

Follow the [previous input convention](blend48.md). Populate `pairs_pct` in request order and replace `--schedule` and `--pilot` with `--input measured.json`. A null `upper_alert` is an abstention. Full regeneration requires previous inputs and dependencies. This run added `--cache` to the batch command using hash-verified local pair matrices.

```sh
shasum -a 256 -c validation/upper48.sha256
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/upper48_batch.py --workers 6
python3 src/upper48_audit.py
python3 -m unittest discover -s tests -p test_upper48.py
```
