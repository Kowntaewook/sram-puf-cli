# Balancing interval misses within each measurement condition

[Korean edition](../ko/within48.md) · [Plan](validation/WITHIN48_PLAN.md) · [Methods](../../METHODS.md) · [Cell comparison CSV](../../results/within48/conditions.csv)

**All 592 cells at 48 paid boards had narrower intervals on stream 12.** Relative to [sides48](sides48.md), mean width fell 9.10% overall and 6.92% on sparse draws. In the 225 sparse cells with a previous increase in tail imbalance, the mean absolute gap fell 38.13%. Minimum coverage by stopping count was 96.10% overall and 96.40% on sparse draws. Cost, point errors and alarms stayed fixed.

**The main remaining issue is the lower endpoint.** Upper misses fell by 2,482 while lower misses rose by 19,878. The largest gap across all cells grew from 2.3725 to 3.5200 pp. The mean gap in the other 71 sparse cells rose 9.04%.

## Reading the two experiments

The reference is the average bit mismatch percentage over all boards and all 36 pairs of nine records per board. A lower miss places the reference below the lower endpoint. An upper miss places it above the upper endpoint. A cell fixes the frame, record combination, target error and decision or paid count. We take the absolute difference between the two miss rates within each cell and then average cells equally. The pooled gap aggregates counts first and can cancel differences in opposing directions.

A sparse draw observes at most one member of the top 5% of boards by complete score, rounding the group size up and retaining the original order for ties. Draws without alarms count too. Evaluation assigns ranks after prediction. At 48 paid boards no sparse draws occurred in legacy51. They occurred in 296 mix57 cells.

We used stream 11 for diagnosis and development and froze the [calculation and protocol](../../validation/within48.sha256) in commit `9ed53ba`. Stream 12 uses fresh assignments of the same boards and records. Each stream includes 40,000 draws per paid 48-board cell for 23,680,000 assignments counted once.

## Why stream 11 deteriorated

### The 225 sparse cells

We fixed the 225 cells where the absolute gap grew from tailfit48 to sides48 in the [previous results](../../results/sides48/signals.csv). The earlier training objective penalized gaps over all draws within each cell. It had no separate sparse objective and fixed the protected lower coefficient at 0.25.

- Of 649 lower misses in the 111 lower-dominant cells, 615 occurred under upper protection without an alarm. There were 57 upper misses.
- Of 625 upper misses in the 114 upper-dominant cells, 296 had protection without an alarm, 227 had an alarm and 102 had no protection. There were 49 lower misses.
- Pooling both groups gave 698 lower and 682 upper misses, a gap of just 0.0040 pp. The mean within-cell gap was 0.3086 pp. In 123 cells, only one or two draws separated the two absolute count differences. Selection on prior deterioration captures some chance variation, so we compared methods on the same cells in a fresh stream.

### Net increase of 57,521 upper misses

The [sequential breakdown](../../results/within48/mechanism.csv) counts 58,386 draws covered by tailfit48 and missed above by sides48. Another 865 previous upper misses recovered. Upper misses rose from 55,602 to 113,123.

| Frame | Linear change | Joint limit | Upper limit | Protection | Net upper misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 22,653 | 3,735 | 5,062 | 0 | 31,450 |
| mix57 | 21,827 | 2,009 | 1,572 | 663 | 26,071 |
| all | 44,480 | 5,744 | 6,634 | 663 | 57,521 |

The old linear adjustment accounted for 77.33% of the net increase. We first applied the linear change to unprotected upper margins, then limited the combined coefficient increase to 0.10 and capped the upper coefficient at 2.70. Finally we changed the protected upper endpoint. The first three steps added 56,858 misses. Each contribution is a net count conditional on that order.

For the 58,386 new upper losses we recomputed the estimate with nine readings on each selected board at fixed weights. Selection lowered the estimate by an average 0.02002 pp and shortening some readings to three lowered it by another 0.11503 pp. The combined underestimate of 0.13506 pp was below the earlier upper margin of 0.14925 pp and above the adjusted margin of 0.12603 pp. Short readings lowered the estimate in 55,722 cases (95.44%). In 29,251 cases that contribution alone exceeded the adjusted margin. The averages condition on these losses.

The new rule adjusted the mean upper margin on those cases to 0.14525 pp and recovered 36,866 draws (63.14%). In the [loss audit](../../results/within48/losses.csv), wider160 identifies cells where width increased in stream 6 and other432 contains the rest. Positive contributions indicate underestimates.

| Group | Prior upper losses | Sparse losses | Short reads below full | Both > 0 | Recovered | Still missed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| wider160 | 18,890 | 74 | 17,415 | 12,268 | 8,348 | 10,542 |
| other432 | 39,496 | 318 | 38,307 | 17,989 | 28,518 | 10,978 |
| all | 58,386 | 392 | 55,722 | 30,257 | 36,866 | 21,520 |

## Changes to the interval

1. Replay the three positions selected for a short board on fully measured peers in its sampling group. Compare with their nine-reading scores and include measured noise by board. This requires no additional readings.
2. Fit the conditional 98th percentiles of two opposite signed residuals. Penalize within-cell tail differences and excess misses separately on all draws and sparse draws. Calibrate the two risk bands separately and retain a minimum of 0.25 standard errors on each side.
3. Keep the protection threshold at 0.02 and alarm threshold at 0.50. Use the previous interval unchanged below 48 boards and outside model support. Prediction excludes the frame and window names and historical deterioration labels.

In each of two frames we fitted the original 24 windows and the 25 additional windows with odd suffixes using stream 11. Quantile fitting used 470,400 assignments. Calibration used 1,960,000 including those rows plus 174,655 additional sparse draws. Refitting reproduced the [model](../../validation/within48.json) byte for byte.

## Retesting the fixed cells on stream 12

The [historical subsets](../../results/within48/history.csv) show mean absolute gaps within cells. Counts of improvements, deteriorations and ties compare with sides48. The first two rows make up worse225. Adding other71 gives the full set.

| Fixed subset | Cells | tailfit48 (pp) | sides48 (pp) | within48 (pp) | Smaller gap | Larger gap | Tied | New minimum (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| lower111 | 111 | 0.0411 | 0.2419 | 0.1606 | 56 | 40 | 15 | 98.9362 |
| upper114 | 114 | 0.2037 | 0.3332 | 0.1954 | 63 | 31 | 20 | 99.0127 |
| worse225 | 225 | 0.1234 | 0.2881 | 0.1783 | 119 | 71 | 35 | 98.9362 |
| other71 | 71 | 0.0871 | 0.1565 | 0.1707 | 22 | 30 | 19 | 98.9339 |
| all | 296 | 0.1147 | 0.2566 | 0.1764 | 141 | 101 | 54 | 98.9339 |

Of the original 225 cells, 119 improved. The 71 that deteriorated within this set are separate from the 71 outside it. Compared with the earlier tailfit48 method, the same 225 cells had 51 improvements, 138 deteriorations and 36 ties. Filter the [individual comparison](../../results/within48/conditions.csv) to stream 12 and the lower111 and upper114 labels to inspect those 225 cells. Negative changes mean smaller gaps.

| Draws | Method | Lower misses | Upper misses | Pooled gap (pp) | Mean cell gap (pp) | Largest gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| all | sides48 | 115,850 | 113,000 | 0.0120 | 0.5008 | 2.3725 |
| all | within48 | 135,728 | 110,518 | 0.1065 | 0.3721 | 3.5200 |
| sparse | sides48 | 803 | 897 | 0.0182 | 0.2566 | 2.3421 |
| sparse | within48 | 950 | 975 | 0.0048 | 0.1764 | 0.9101 |

Across all 592 cells the mean gap fell 25.70%, with 330 improvements, 258 deteriorations and four ties. The [overall pooled gap](../../results/within48/balance.csv) increased. The largest gap occurred in legacy51 window new_50 at the 0.5 pp target. Lower misses rose from 226 to 1,415 and upper misses from zero to seven, lowering coverage from 99.4350% to 96.4450%. This cell had no sparse draws.

Among sparse cells the mean gap fell 31.23%. The [risk bands](../../results/within48/protection.csv) distinguish unprotected draws, protected draws without an alarm (quiet), and protected draws with an alarm (alert). Width and coverage here are weighted by the number of sparse draws.

| Risk band | Sparse draws | Old coverage (%) | New coverage (%) | Old width (pp) | New width (pp) | New lower misses | New upper misses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| unprotected | 10,127 | 97.8375 | 97.8967 | 0.25448 | 0.23081 | 1 | 212 |
| quiet | 331,331 | 99.6541 | 99.6212 | 0.55497 | 0.51596 | 936 | 319 |
| alert | 175,410 | 99.8090 | 99.7395 | 0.56725 | 0.52948 | 13 | 444 |
| all | 516,868 | 99.6711 | 99.6276 | 0.55325 | 0.51496 | 950 | 975 |

### New losses and gains

Each stream counts a gain when sides48 missed and within48 covered. Losses reverse that comparison.

| Stream | Old upper misses | New upper misses | Old lower misses | New lower misses | Gained | Lost above | Lost below |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 113,123 | 110,883 | 115,683 | 134,880 | 126,385 | 57,137 | 86,205 |
| 12 | 113,000 | 110,518 | 115,850 | 135,728 | 126,602 | 57,169 | 86,829 |

On stream 12 upper misses fell by 7,696 in legacy51 and rose by 5,214 in mix57. Lower misses rose by 2,871 and 17,007 respectively. Net misses rose by 17,396, reducing mean coverage by 0.0735 pp with a paired Monte Carlo standard error of 0.0022 pp. Among sparse draws there were 147 more lower misses and 78 more upper misses.

### Calibration and coverage above target

In the [control comparison](../../results/within48/summary.csv), uncalibrated uses the two residual quantiles directly. The lower_only and upper_only controls change just the indicated endpoint. The last column counts cells with observed coverage below 95% over all draws.

| Method | Mean width (pp) | Mean coverage (%) | Min (%) | Cells ≥99% | Sparse min (%) | Cells <95% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| tailfit48 | 0.29897 | 99.2109 | 96.3875 | 409 | 98.5096 | 0 |
| sides48 | 0.28092 | 99.0336 | 97.3575 | 365 | 97.6579 | 0 |
| uncalibrated | 0.20588 | 97.2999 | 92.3025 | 0 | 82.9698 | 28 |
| lower_only | 0.26211 | 98.9496 | 96.4625 | 346 | 97.5869 | 0 |
| upper_only | 0.27418 | 99.0441 | 97.3400 | 364 | 98.0276 | 0 |
| within48 | 0.25537 | 98.9601 | 96.4450 | 278 | 98.9339 | 0 |

Before calibration, 28 full cells and 86 sparse cells fell below 95%. After calibration mean coverage at 48 boards exceeded the target by 3.9601 pp. Mean coverage rose from 98.9175% to 98.9583% in legacy51 and fell from 99.1496% to 98.9619% in mix57. Substantial excess coverage remains overall and on sparse draws.

## Coverage by board count

Three pilot boards determine a stopping decision (stops) at 24, 36 or 48. Full nine-reading reservations are 36, 30, 24 and 24 boards at the 0.2, 0.3, 0.4 and 0.5 pp targets. Paid count is the larger of the decision and reservation. Identical events share draws, and the 36-board paid union at target 0.2 pp was sampled separately.

| View | Boards | Cells | Minimum (%) | Lower bound (%) | Sparse cells | Sparse pooled (%) | Sparse min (%) | Sparse bound (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stops | 24 | 604 | 96.0975 | 95.7897 | 596 | 99.4774 | 96.3961 | 95.8661 |
| stops | 36 | 593 | 97.1750 | 96.9290 | 593 | 99.8760 | 96.6912 | 96.0064 |
| stops | 48 | 592 | 96.4450 | 96.0539 | 296 | 99.6276 | 98.9339 | 97.2758 |
| paid | 24 | 302 | 96.0975 | 95.7897 | 298 | 99.5193 | 97.2566 | 96.9206 |
| paid | 30 | 151 | 96.3850 | 96.0878 | 149 | 99.0606 | 96.3961 | 95.9356 |
| paid | 36 | 595 | 96.6350 | 96.3475 | 593 | 99.8758 | 96.7684 | 96.2087 |
| paid | 48 | 592 | 96.4450 | 96.0539 | 296 | 99.6276 | 98.9339 | 97.2758 |

All 1,789 reachable decision cells and 1,640 paid cells cleared 95%. So did all 1,485 decision and 1,336 paid cells with sparse draws in mixed frames. The bounds are the minimum one-sided Wilson lower bounds with Bonferroni correction for the planned cells across both views per frame and method. Sparse coverage uses the number of sparse draws as a separate denominator, omitting empty cells. The 752 natural stopping cells had minimum coverage 96.1900% and a minimum bound of 95.8372%.

## Alarms and cost

The [paid alarms in mixed frames](../../results/within48/detector.csv) agreed on matched assignments. At 48 boards, 341,458 sparse draws had no alarm. Recall remains low.

| Paid boards | Sparse draws | True positives | False positives | Recall (%) | Precision (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 7,364,291 | 6,366,766 | 166,935 | 86.45 | 97.45 |
| 30 | 2,677,603 | 2,166,941 | 74,697 | 80.93 | 96.67 |
| 36 | 6,081,488 | 4,280,149 | 684,878 | 70.38 | 86.21 |
| 48 | 516,868 | 175,410 | 92,802 | 33.94 | 65.40 |
| all | 16,640,250 | 12,989,266 | 1,019,312 | 78.06 | 92.72 |

The last three columns of the [cost comparison](../../results/within48/savings.csv) use 20,000 ordinary assignments per original record combination and target. Savings measure the reduction in record count from always sampling 48 boards with the same reservations, averaging 315 records. Cash expenditures were not measured. RMSE and width weight all paid cells equally across windows.

| Frame | Paid cells | RMSE (pp) | Old width (pp) | New width (pp) | Boards | Records | Saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.19468 | 0.44943 | 0.44052 | 34.97 | 275.90 | 12.41 |
| mix57 | 814 | 0.20610 | 0.51696 | 0.50729 | 34.91 | 275.73 | 12.47 |
| mix66 | 4 | 0.04377 | 0.20673 | 0.20673 | 28.50 | 256.50 | 18.57 |
| m3 | 8 | 0.02197 | 0.09943 | 0.09943 | 28.50 | 256.50 | 18.57 |

Measurement counts and point errors matched in 1,504 cost pairs and 8,362 supported evaluation pairs across both streams. The maximum was 48 boards and both methods had mean RMSE of 0.13090 pp at 48. Across 1,632 mixed paid cells, width fell 1.92% from 0.48252 to 0.47325 pp and excess coverage fell from 4.4605 to 4.4338 pp. Mean width under natural stopping fell 1.78% in mixed frames.

## Scope

The [window comparison](../../results/within48/splits.csv) separates original windows, additional windows used for fitting and additional windows outside the fit.

| Window set | Cells | Old width (pp) | New width (pp) | Old coverage (%) | New coverage (%) | New minimum (%) | Sparse minimum (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| original | 192 | 0.25440 | 0.22502 | 99.1030 | 98.9391 | 98.1325 | 98.9362 |
| extra_fit | 200 | 0.29490 | 0.27151 | 99.0008 | 98.9831 | 98.4575 | 99.1736 |
| extra_outside | 200 | 0.29240 | 0.26836 | 98.9998 | 98.9573 | 96.4450 | 98.9339 |

We inspected some development draws from every window, including those outside the fit. We kept the rule fixed after scoring stream 12. The experiment reuses devices, so coverage on new semiconductor families and arbitrary distributions remains unverified.

## CLI and reproduction

Reporting and single estimates use the Python standard library. The example pilot scores illustrate the format. For measured inputs, follow the [existing record order](gate48.md) and replace the schedule and pilot flags with `--input measured.json`. For views with target breakdowns, the overall row has `target=all`.

```sh
python3 src/within48.py --view changes --repeat 12 --source mixed --group paid --stop 48
python3 src/within48.py --view balance --repeat 12 --source all --cohort all --group sparse
python3 src/within48.py --view history --repeat 12 --subset worse225
python3 src/within48.py --view mechanism --repeat 11 --source all --cohort all
python3 src/within48.py --view losses --repeat 11 --source all --cohort all --format json
python3 src/within48.py --view sparse --repeat 12 --source all --group stops --method within48
python3 src/within48.py --view protection --repeat 12 --source all --cohort all --method within48 --band all
python3 src/within48.py --view detector --repeat 12 --source all --boards 48 --format json
python3 src/within48.py --view splits --repeat 12 --source all --boards 48 --split extra_outside
python3 src/within48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3
python3 src/within48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3 --pilot 5 9 5
```

The [rebuild environment](../../requirements-within48.txt) uses Python 3.12. Fitting, measured schedule checks and full simulation need the source matrices. This run added `--cache` to those three commands for verified local matrices. The live and batch paths agreed on protection and alarms across 316 measured schedules, with maximum point or endpoint discrepancy 1.78 × 10⁻¹⁵ pp. Use an unused path for refit.json. The audit and tests work from the included tables.

```sh
shasum -a 256 -c validation/within48.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 src/within48_fit.py --workers 3 --output refit.json
cmp validation/within48.json refit.json
python3 src/within48_livecheck.py
python3 src/within48_batch.py --workers 9
python3 src/within48_audit.py
python3 -m unittest discover -s tests -p test_within48.py
```
