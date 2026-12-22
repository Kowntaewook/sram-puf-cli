# Conditional margins and upper-limit misses at 48 boards

[Korean edition](../ko/tailfit48.md) · [Plan](validation/TAILFIT48_PLAN.md) · [Methods](../../METHODS.md) · [Results](../../results/tailfit48/)

**All 592 cells at 48 boards narrowed under fresh assignment, with a mean width reduction of 26.55%.** Mean coverage fell from 99.50% to 99.21%. Empirical coverage and adjusted lower bounds exceeded 95% in every stopping cell and every nonempty sparse cell. Upper misses fell by 51.52%, but 128,369 draws became new lower misses. Mean coverage still exceeded the target by 4.21 percentage points.

## How 99.50% coverage coexisted with 54,175 upper losses

The reference is the mean bit mismatch rate over all devices and all 36 pairs of nine readings on each device. An upper miss occurs when the upper endpoint falls below the reference. A lower miss occurs when the lower endpoint exceeds it. Average coverage uses all assignments. **The 54,175 losses were assignments covered by [recall48](recall48.md) that [recover48](recover48.md) missed on the upper side.** We counted each of the 23,680,000 paid draws across 592 cells at 48 boards once in stream 9.

In the [earlier ablation](../../results/recover48/cohorts.csv), the upper buffer added 35,772 hits and the lower floor added 1,805. These recoveries lie on opposite sides of the interval and cannot overlap. Removing both leaves 23,525,028 hits, or 99.3456% coverage. The base interval already accounts for 96.48% of the excess above 95%. After predicting the signed error, the old rule still used common baseline margins of 1.10 and 1.50 standard errors across all 48-board draws.

Removing the buffer across the board leaves 109 sparse cells below 95%. The historical group of 160 cells with wider intervals retained 99.9660% coverage without the buffer. Nearly all upper losses occurred in the other 432 cells. These groups serve only to trace earlier results.

| Group | Old upper losses | Sparse losses | Reading error > 0 | Both > 0 | Recovered | Still missed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| wider160 | 2 | 0 | 2 | 2 | 2 | 0 |
| other432 | 54,173 | 40 | 53,641 | 27,412 | 45,165 | 9,008 |
| all | 54,175 | 40 | 53,643 | 27,414 | 45,167 | 9,008 |

**Short readings contributed most of the underestimation on the historical upper losses.** After prediction we rescored the same selected devices with the same weights using all nine readings. Across the 54,175 losses, device selection lowered the estimate by 0.01937 pp on average. Reading some devices only three times lowered it by another 0.18820 pp. The average combined error was 0.20757 pp before rounding the components. The average upper margin fell from 0.27639 pp with recall48 to 0.15081 pp with recover48. In 36,672 cases the short-reading error alone exceeded the latter margin. These conditional averages apply to the loss subset.

The old model predicted a nonpositive error on 30,954 of the losses. The record-position statistic defined below was under 0.20 on 47,464. Only two had upper protection. The new rule raised the average upper margin on these draws to 0.29114 pp and recovered 45,167 (83.37%). Additional windows contributed 46,888 of the original losses. The 0.4 pp target had the most losses at 23,686. These groupings overlap.

## What changed

1. We predict the residual left after the earlier signed prediction, using paid observations. A larger conditional 98th percentile allows more room above the point. The protected upper limit remains unchanged when the risk score reaches 0.02. The displayed alert still requires 0.50.
2. We compute the largest mean record-position offset on devices with nine readings and divide by the standard deviation of all paid scores. The lower coefficient is 0.75 below a standardized offset of 0.20 and 0.50 otherwise. We retain the previous floor on this margin.
3. The rule applies only with 48 paid devices and an active recover48 model. Other intervals, schedules, point estimates and alerts are unchanged.

We fit the [model](../../validation/tailfit48.json) on 392,000 stream 9 draws and [froze the files](../../validation/tailfit48.sha256) before scoring stream 10. Stream 9 provided diagnostic and development data. Stream 10 used new assignments of the same devices. We did not retune after evaluation.

## Fresh assignment results

### Contribution of each change at 48 boards

The [comparison](../../results/tailfit48/summary.csv) changes one endpoint at a time in lower_only and upper_only. The flat_upper control uses the new lower limit with a constant upper coefficient of 1.00 outside the protected set. The final column counts cells below 95% coverage across all their draws.

| Method | Mean width (pp) | Mean coverage (%) | Min (%) | Cells ≥99% | Sparse min (%) | Cells <95% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| recover48 | 0.40693 | 99.5037 | 97.3600 | 519 | 98.8530 | 0 |
| lower_only | 0.35424 | 98.9616 | 96.0975 | 284 | 98.8530 | 0 |
| upper_only | 0.35160 | 99.7535 | 98.6175 | 577 | 98.7814 | 0 |
| flat_upper | 0.30064 | 98.1550 | 91.7700 | 171 | 98.7814 | 28 |
| tailfit48 | 0.29891 | 99.2114 | 96.1925 | 407 | 98.7814 | 0 |

Changing only the lower endpoint brought mean coverage to 98.96% while leaving the earlier upper misses in place. Changing only the upper endpoint reduced width but raised mean coverage to 99.75%. Together the changes passed all 28 cells that failed with the fixed 1.00 coefficient. Cells at or above 99% coverage fell from 519 to 407. Coverage decreased in 469 cells and increased in 123.

### Losses by side and recoveries

The first four counts in the [paid 48-board comparison](../../results/tailfit48/losses.csv) are all misses by side and method. The last three count changes in coverage from recover48 to tailfit48.

| Stream | Old upper misses | New upper misses | Old lower misses | New lower misses | Gained | Lost above | Lost below |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 114,730 | 55,024 | 2,665 | 132,042 | 86,338 | 26,632 | 129,377 |
| 10 | 114,799 | 55,650 | 2,717 | 131,086 | 86,279 | 27,130 | 128,369 |

On fresh assignments the rule recovered 45,085 of 54,233 (83.13%) analogous upper losses. The interval change also introduced 27,130 upper and 128,369 lower misses. Both methods covered 62,598 of 62,601 cases previously lost to an earlier lower cut. Net misses rose by 69,220. The coverage difference was −0.2923 pp with a paired Monte Carlo standard error of 0.0021 pp.

Upper misses in [other432](../../results/tailfit48/cohorts.csv) fell from 114,634 to 49,066, while those in wider160 rose from 165 to 6,584. Minimum coverage in the latter group was 97.7950%. The change introduced 117,214 lower misses in other432 and 11,155 in wider160. The lower endpoint could rise where the inherited floor did not apply or where the old margin exceeded that floor.

### Coverage by decision and paid count

We drew 40,000 assignments per reachable conditional event. The stops view records the pilot decision. The paid view also accounts for the reservation. Identical events share samples and we never sum the two views. The paid 36 event at a target of 0.2 pp is a separately sampled union of stops at 24 and 36.

A [sparse draw](../../results/tailfit48/sparse.csv) includes at most one of the top 5% of devices by full score in a mixed frame, rounding the top count up. We use full ranks only for scoring after prediction and include unflagged draws. Only mix57 has sparse draws at 48. The 296 legacy51 cells at that count have no sparse rate.

| View | Boards | Cells | Minimum (%) | Lower bound (%) | Sparse cells | Sparse pooled (%) | Sparse min (%) | Sparse bound (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stops | 24 | 604 | 96.1375 | 95.8312 | 596 | 99.4759 | 96.3803 | 95.9210 |
| stops | 36 | 593 | 97.2400 | 96.9966 | 593 | 99.8772 | 97.0662 | 96.4249 |
| stops | 48 | 592 | 96.1925 | 95.7890 | 296 | 99.9001 | 98.7814 | 96.9239 |
| paid | 24 | 302 | 96.1375 | 95.8312 | 298 | 99.5151 | 97.2525 | 96.9145 |
| paid | 30 | 151 | 96.4625 | 96.1683 | 149 | 99.0649 | 96.3803 | 95.9210 |
| paid | 36 | 595 | 96.5175 | 96.2254 | 593 | 99.8764 | 96.5905 | 96.0128 |
| paid | 48 | 592 | 96.1925 | 95.7890 | 296 | 99.9001 | 98.7814 | 96.9239 |

All 1,789 stopping and 1,640 paid cells exceeded 95% on both empirical coverage and the adjusted lower bound. All 1,485 stopping and 1,336 paid cells with sparse draws passed both checks as well. The one-sided Wilson bounds use Bonferroni correction across planned cells in both views per source and method. The lowest adjusted bounds were 95.7890% overall and 95.9210% for sparse draws. The separate 752 natural cells had a minimum observed coverage of 96.19%.

### Alerts and measurement cost

The [alert table](../../results/tailfit48/detector.csv) counts paid events once and applies to both methods. Both reuse the same alert decision. We also checked the stream 9 alert and true positive counts against the archived results.

| Paid boards | Sparse draws | True positives | False positives | Recall (%) | Precision (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 7,367,379 | 6,369,397 | 166,843 | 86.45 | 97.45 |
| 30 | 2,680,888 | 2,170,238 | 74,387 | 80.95 | 96.69 |
| 36 | 6,074,574 | 4,277,850 | 684,828 | 70.42 | 86.20 |
| 48 | 517,296 | 175,066 | 92,280 | 33.84 | 65.48 |
| all | 16,640,137 | 12,992,551 | 1,018,338 | 78.08 | 92.73 |

At 48 boards the new interval covered 341,894 of 342,230 unflagged sparse draws. Pooled sparse coverage rose slightly from 99.8842% to 99.9001%, while the minimum fell from 98.8530% to 98.7814%. Recall remains low at 33.84%. A quiet alert cannot establish that the sample contains enough top-scoring devices.

We used 20,000 ordinary assignments per [cost cell](../../results/tailfit48/savings.csv). The final three columns cover natural stopping in the original raw windows. A fixed 48-board design with the same reservations averages 315 records. Savings measure the reduction in records from this baseline. RMSE and width average the paid cells across all windows with equal weights.

| Frame | Paid cells | RMSE (pp) | Old width (pp) | New width (pp) | Boards | Records | Saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.19465 | 0.49001 | 0.45373 | 34.97 | 275.91 | 12.41 |
| mix57 | 814 | 0.20607 | 0.56805 | 0.52577 | 34.92 | 275.77 | 12.45 |
| mix66 | 4 | 0.04375 | 0.20708 | 0.20708 | 28.50 | 256.50 | 18.57 |
| m3 | 8 | 0.02200 | 0.09942 | 0.09942 | 28.50 | 256.50 | 18.57 |

Across streams 9 and 10, all 1,504 billing pairs and 8,362 supported evaluation pairs matched on cost and point errors. Peak paid count was 48. Both rules had a mean RMSE of 0.13082 pp at 48. Across 1,632 mixed paid cells, mean width fell from 0.52824 to 0.48906 pp (7.42%) and mean excess from 4.6304 to 4.5243 pp. Mixed natural width fell by 7.70% on average.

### Windows excluded from fitting

The [48-board split](../../results/tailfit48/splits.csv) separates the original 24 windows and the additional 50. Of the latter, 25 with odd suffixes were used for fitting (extra_fit) and 25 with even suffixes were excluded (extra_outside). Each set spans 200 cells across two frames and four targets.

| Window set | Cells | Old width (pp) | New width (pp) | Old coverage (%) | New coverage (%) | New minimum (%) | Sparse minimum (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| original | 192 | 0.36573 | 0.27718 | 99.7874 | 99.2417 | 96.1925 | 99.5028 |
| extra_fit | 200 | 0.42954 | 0.31029 | 99.3508 | 99.1783 | 97.5050 | 99.0057 |
| extra_outside | 200 | 0.42386 | 0.30838 | 99.3844 | 99.2154 | 98.2775 | 98.7814 |

We inspected some draws from every window during development. The number of omitted devices can also indicate frame composition. The results measure repeatability under new assignments of the same devices and records. Coverage on new hardware and a universal 95% guarantee remain unverified.

## CLI and reproduction

Reading tables and computing a measured interval require the Python standard library. The pilot values are examples. Use aligned record positions in the [existing format](gate48.md) and replace `--schedule` and `--pilot` with `--input measured.json` for measurements. A null `upper_quantile_se` indicates that the prior interval is unchanged.

```sh
python3 src/tailfit48.py --view changes --repeat 10 --source mixed --group paid --stop 48
python3 src/tailfit48.py --view sparse --repeat 10 --source all --group stops --method tailfit48
python3 src/tailfit48.py --view losses --repeat 9 --source all --cohort all --format json
python3 src/tailfit48.py --view detector --repeat 10 --boards 48 --source all --format json
python3 src/tailfit48.py --view splits --repeat 10 --source all --boards 48 --split extra_outside
python3 src/tailfit48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3
python3 src/tailfit48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3 --pilot 5 9 5
```

The [offline environment](../../requirements-recover48.txt) used Python 3.12. Training and batch reproduction require the original measurements. We appended `--cache` to both commands to reuse verified local matrices and reproduced the frozen model byte for byte. The audit and tests run from the published tables. Choose an unused path for `refit.json`.

```sh
shasum -a 256 -c validation/tailfit48.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 src/tailfit48_fit.py --workers 2 --output refit.json
cmp validation/tailfit48.json refit.json
python3 src/tailfit48_batch.py --workers 9
python3 src/tailfit48_audit.py
python3 -m unittest discover -s tests -p test_tailfit48.py
```
