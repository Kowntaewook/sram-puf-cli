# Reducing lower misses and the largest gap between the two tails

[Korean edition](../ko/limit48.md) · [Plan](validation/LIMIT48_PLAN.md) · [Methods](../../METHODS.md) · [Results by condition](../../results/limit48/conditions.csv)

**On fresh assignments, limit48 reduced lower misses by 9.90% and the largest gap between the two miss rates by 63.30%.** Across 592 paid 48-board cells the gap fell from 3.5625 to 1.3075 pp. Mean width fell by 3.12% overall and by 2.43% on sparse draws. The minimum observed coverage by stopping decision was 96.025% overall and 96.473% on nonempty sparse subsets. The bill, RMSE and alarms matched within48.

Upper misses increased by 27,014. The maximum sparse gap rose from 0.7072 to 0.8487 pp. All windows contributed to development. This comparison tests new assignments of existing boards and does not establish performance on unseen devices.

## What the comparison measures

The reference is the mean device score using all 36 pairs from nine records per board. A lower miss puts the reference below the interval, an upper miss above it. We take the absolute difference between those two rates within each cell. Its maximum identifies large errors that can cancel when cells are pooled.

Stream 12 provided the [diagnosis](within48.md) and 2.96 million development draws, the first 5,000 in each cell across all 24 original and 50 additional windows per frame. We froze the [rule and evaluation plan](../../validation/limit48.sha256) in commit `fbd5820` before stream 13 reassigned the same boards and records. Each stream used 40,000 assignments per paid 48-board cell across 592 cells. We count misses only in the paid view to avoid counting the same events twice.

## Why lower misses increased in stream 12

Lower misses rose from 115,850 with sides48 to 135,728 with within48. The 86,829 new losses minus 66,951 recoveries give 19,878 additional misses. Of those, 17,007 came from mix57. The four largest gaps were all in legacy51, window new_50.

| Frame | Unprotected equation | Protected equation | 75% to 57% | 57% to zero | Net lower misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| legacy51 | -19,392 | 0 | 7,198 | 15,065 | 2,871 |
| mix57 | 11,293 | -1,400 | 2,174 | 4,940 | 17,007 |
| all | -8,099 | -1,400 | 9,372 | 20,005 | 19,878 |

The [decomposition](../../results/limit48/mechanism.csv) first changes the lower formula for unprotected and then protected draws while retaining the prior lower floor. Next it reduces the floor from 75% of the original margin to 57% and finally to zero. Protection refers to the 0.02 risk threshold. A separate eligibility rule determines whether the lower floor applies. The two equations removed 9,499 misses, while reducing and dropping the floor added 29,377. In mix57 the unprotected equation alone added 11,293, so removing the floor explains only part of the increase. Contributions depend on this order. Grouping the actual net change by risk gives 17,634 unprotected, 2,405 protected without an alert and -161 alerted.

Among those 86,829 losses, recomputing complete readings on the same selected boards gave a mean selection error of 0.07794 pp. Short readings added 0.13656 pp on average. The mean lower margin fell from 0.24864 to 0.20441 pp. These means are conditional on a new loss.

### Why the gap reached 3.52 pp

The new_50 window uses records 3 through 10 and record 20. It was outside the earlier residual tree fit. In legacy51 the four targets added 3,741 lower misses and had no sparse assignments. The 75% and 57% columns change only the lower floor in within48. The no-floor column reproduces within48.

| Target (pp) | Prior lower | Lower with 75% floor | Lower with 57% floor | Lower without floor | Prior upper | Upper after change | Gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.2 | 154 | 193 | 426 | 877 | 1 | 1 | 2.1900 |
| 0.3 | 199 | 216 | 487 | 1,041 | 2 | 1 | 2.6000 |
| 0.4 | 273 | 273 | 525 | 1,260 | 1 | 13 | 3.1175 |
| 0.5 | 226 | 242 | 491 | 1,415 | 0 | 7 | 3.5200 |

At the 0.5 pp target the difference between 1,415 lower and seven upper misses in 40,000 draws was 3.52 pp. Selection and short-reading errors were both positive in 1,049 of the 1,252 new lower losses. Their sum averaged 0.07479 pp while the mean lower margin fell from 0.11381 to 0.06646 pp. Restoring the prior floor alone recovered 1,173 losses. Setting the floor to 57% of the original margin recovered 924.

## What changed

Restoring the full prior floor widens intervals. The new rule keeps 57% of the original margin where eligible. It adjusts both margins with observed variation and distribution shape. During fitting we penalize width and absolute tail gaps above 0.95 pp. That threshold is a training parameter. We report the actual maximum in evaluation. The [equations](../../METHODS.md) give the adjustment order and coefficients. Prediction uses no source or window identifiers and no unmeasured scores.

## Paired results on stream 13

| Draws | Method | Lower misses | Upper misses | Pooled gap (pp) | Mean cell gap (pp) | Largest gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| all | within48 | 134,701 | 110,088 | 0.1039 | 0.3706 | 3.5625 |
| all | limit48 | 121,365 | 137,102 | 0.0665 | 0.3279 | 1.3075 |
| sparse | within48 | 1,018 | 932 | 0.0166 | 0.1769 | 0.7072 |
| sparse | limit48 | 934 | 1,081 | 0.0284 | 0.1872 | 0.8487 |

The gap decreased in 349 cells, increased in 239 and tied in four. The maximum fell by 63.30%. The new worst cell was mix57, records_01_09, target 0.2 pp. Its own gap fell from 1.4875 to 1.3075 pp. Width decreased in 444 cells and increased in 148. Lower misses decreased in 283, increased in 307 and tied in two. The larger reductions drove the aggregate gain.

| Frame | New lower losses | Lower recoveries | Net lower | New upper losses | Upper recoveries | Net upper |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 10,861 | 21,048 | -10,187 | 16,782 | 7,304 | 9,478 |
| mix57 | 9,853 | 13,002 | -3,149 | 20,791 | 3,255 | 17,536 |
| all | 20,714 | 34,050 | -13,336 | 37,573 | 10,559 | 27,014 |

Lower and upper miss rates changed by −0.05632 and +0.11408 pp, with paired Monte Carlo standard errors of 0.00099 and 0.00093 pp. The combined 13,678 extra misses lowered mean coverage from 98.9663% to 98.9085%. With fixed draws, reducing both lower misses and excess coverage requires upper misses to rise by more than the drop in lower misses. Coverage still exceeds 95% by 3.9085 pp.

### Tracking the previous four worst cells

| Target (pp) | Old lower | New lower | Old upper | New upper | Old gap (pp) | New gap (pp) | Old width (pp) | New width (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.2 | 895 | 323 | 0 | 0 | 2.2375 | 0.8075 | 0.10719 | 0.11910 |
| 0.3 | 1,017 | 407 | 2 | 3 | 2.5375 | 1.0100 | 0.11702 | 0.12859 |
| 0.4 | 1,229 | 465 | 13 | 11 | 3.0400 | 1.1350 | 0.13464 | 0.14326 |
| 0.5 | 1,428 | 459 | 3 | 2 | 3.5625 | 1.1425 | 0.13152 | 0.14059 |

All four intervals widened as lower protection increased. The prior maximum was 3.52 pp in stream 12. The correct baseline for comparison on stream 13 is 3.5625 pp.

### Which changes mattered?

| Method | Mean width (pp) | Mean coverage (%) | Min (%) | Cells ≥99% | Sparse min (%) | Cells <95% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| sides48 | 0.28091 | 99.0357 | 97.2925 | 366 | 98.4738 | 0 |
| within48 | 0.25537 | 98.9663 | 96.4225 | 286 | 99.0008 | 0 |
| floor_only | 0.26556 | 99.0905 | 98.2675 | 383 | 99.0008 | 0 |
| reweight_only | 0.25479 | 98.9531 | 96.7275 | 237 | 99.0008 | 0 |
| lower_only | 0.25869 | 99.0226 | 98.2775 | 304 | 99.0019 | 0 |
| upper_only | 0.24409 | 98.8522 | 96.4250 | 164 | 98.9808 | 0 |
| limit48 | 0.24741 | 98.9085 | 98.1850 | 199 | 98.9336 | 0 |

- floor_only restores the sides48 floor in within48. It reached 105,289 lower misses and a maximum gap of 1.4875 pp. This control performs well on lower misses alone but increases width and excess coverage.
- reweight_only changes the unprotected lower equation without restoring the floor. It includes reducing the minimum from 0.25 to 0.15 standard errors. It yielded 137,807 lower misses and a maximum gap of 3.2575 pp.
- lower_only and upper_only each substitute one endpoint from limit48. The former increases mean width. The latter retains the prior lower misses. The new rule still has 6,154 more lower misses than the 115,211 observed with the earlier sides48.

### Record combinations

| Window set | Cells | Old width (pp) | New width (pp) | Old coverage (%) | New coverage (%) | New minimum (%) | Sparse minimum (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| original | 192 | 0.22498 | 0.22470 | 98.9420 | 99.0995 | 98.1850 | 99.0019 |
| extra_odd | 200 | 0.27152 | 0.25947 | 98.9922 | 98.8073 | 98.2900 | 98.9336 |
| extra_even | 200 | 0.26840 | 0.25716 | 98.9636 | 98.8264 | 98.2725 | 98.9536 |

We split additional windows by odd and even suffixes. All three sets contributed to this calibration. The original 192 cells showed higher excess coverage and little reduction in width. Across mixed frames, mean width fell by 0.61% for 1,632 paid cells and 0.66% for 596 natural cells. Across all 752 natural cells the minimum coverage was 96.14% and the minimum adjusted bound was 95.79%.

### What remains in sparse draws

The 517,828 sparse assignments saw 84 fewer lower misses and 149 more upper misses. Unprotected upper misses rose from 189 to 282, accounting for 93 of the increase. Both methods had their largest sparse gap in mix57, new_43, target 0.4 pp. In 1,414 draws the lower and upper counts changed from one and 11 to zero and 12. Coverage was unchanged in that cell but the gap rose from 0.7072 to 0.8487 pp. The mean sparse gap also increased. Passing coverage and balancing tails are separate criteria.

## Coverage by board count

The stopping decision uses the three pilots. The paid count also includes the complete readings reserved for the target. This accounts for the separate paid count of 30 and the 36-board union at target 0.2. Empty subsets have no rate. The bounds are one-sided Wilson lower bounds with the previous Bonferroni correction per frame and method. Conditional, sparse and natural results are separate families.

| View | Boards | Cells | Minimum (%) | Lower bound (%) | Sparse cells | Sparse pooled (%) | Sparse min (%) | Sparse bound (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stops | 24 | 604 | 96.0250 | 95.7146 | 596 | 99.4774 | 96.4732 | 96.0188 |
| stops | 36 | 593 | 97.1625 | 96.9160 | 593 | 99.8748 | 96.9933 | 96.3382 |
| stops | 48 | 592 | 98.1850 | 97.8967 | 296 | 99.6109 | 98.9336 | 96.9569 |
| paid | 24 | 302 | 96.0250 | 95.7146 | 298 | 99.5122 | 97.2770 | 96.9396 |
| paid | 30 | 151 | 96.4325 | 96.1371 | 149 | 99.0778 | 96.4732 | 96.0188 |
| paid | 36 | 595 | 96.6400 | 96.3527 | 593 | 99.8749 | 96.9710 | 96.4262 |
| paid | 48 | 592 | 98.1850 | 97.8967 | 296 | 99.6109 | 98.9336 | 96.9569 |

## Sparse draws and alerts

Sparse means at most one sampled device among the top 5% of complete scores, rounding the device count up with stable ties. The evaluation labels include draws without an alert. At 48 paid boards only mix57 has nonempty sparse cells. Width and coverage in the following table are weighted by draw count.

| Risk band | Sparse draws | Old coverage (%) | New coverage (%) | Old width (pp) | New width (pp) | New lower misses | New upper misses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| unprotected | 9,845 | 98.0802 | 97.1356 | 0.23300 | 0.23303 | 0 | 282 |
| quiet | 332,546 | 99.6040 | 99.6232 | 0.51581 | 0.50328 | 915 | 338 |
| alert | 175,437 | 99.7469 | 99.7264 | 0.52935 | 0.51612 | 19 | 461 |
| all | 517,828 | 99.6234 | 99.6109 | 0.51502 | 0.50249 | 934 | 1,081 |

The next table keeps the stream 11 selection fixed. It compares the mean absolute gap in the same cells on stream 13. Counts of smaller and larger gaps use within48 as the reference. These subsets were selected using earlier outcomes.

| Fixed subset | Cells | sides48 (pp) | within48 (pp) | limit48 (pp) | Smaller gap | Larger gap | Tied | New minimum (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| lower111 | 111 | 0.2373 | 0.1793 | 0.1671 | 44 | 43 | 24 | 99.0019 |
| upper114 | 114 | 0.3198 | 0.1812 | 0.2152 | 19 | 63 | 32 | 98.9808 |
| worse225 | 225 | 0.2791 | 0.1803 | 0.1915 | 63 | 106 | 56 | 98.9808 |
| other71 | 71 | 0.1715 | 0.1663 | 0.1738 | 23 | 26 | 22 | 98.9336 |
| all | 296 | 0.2533 | 0.1769 | 0.1872 | 86 | 132 | 78 | 98.9336 |

| Paid boards | Sparse draws | True positives | False positives | Recall (%) | Precision (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 7,368,915 | 6,370,107 | 167,198 | 86.45 | 97.44 |
| 30 | 2,678,857 | 2,166,580 | 74,177 | 80.88 | 96.69 |
| 36 | 6,075,776 | 4,277,688 | 686,640 | 70.41 | 86.17 |
| 48 | 517,828 | 175,437 | 92,005 | 33.88 | 65.60 |
| all | 16,641,376 | 12,989,812 | 1,020,020 | 78.06 | 92.72 |

## Cost and estimation error

Billing and point errors match within each paired cell. In the next table RMSE and width are means across supported paid cells. Board and record counts use ordinary draws in the original raw phase. Savings use the same 315-record reference and measure record count, without pricing boards or labor.

| Frame | Paid cells | RMSE (pp) | Old width (pp) | New width (pp) | Boards | Records | Saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.19464 | 0.44047 | 0.43891 | 34.95 | 275.85 | 12.43 |
| mix57 | 814 | 0.20608 | 0.50730 | 0.50308 | 34.92 | 275.75 | 12.46 |
| mix66 | 4 | 0.04373 | 0.20663 | 0.20663 | 28.50 | 256.50 | 18.57 |
| m3 | 8 | 0.02201 | 0.09940 | 0.09940 | 28.50 | 256.50 | 18.57 |

## Reproduction

The CLI uses the Python standard library. The paired summaries are in [changes](../../results/limit48/changes.csv), [tail counts](../../results/limit48/losses.csv) and [sparse coverage](../../results/limit48/sparse.csv).

```sh
python3 src/limit48.py --view changes --repeat 13 --source mixed --group paid --stop 48
python3 src/limit48.py --view balance --repeat 13 --source all --cohort all --group all
python3 src/limit48.py --view signals --repeat 12 --source legacy51 --scenario new_50 --group paid --target 0.5 --stop 48 --format json
python3 src/limit48.py --view history --repeat 13 --subset worse225
python3 src/limit48.py --view mechanism --repeat 12 --source all --cohort all
python3 src/limit48.py --view losses --repeat 12 --source all --cohort all --format json
python3 src/limit48.py --view sparse --repeat 13 --source all --group stops --method limit48
python3 src/limit48.py --view protection --repeat 13 --source all --cohort all --method limit48 --band all
python3 src/limit48.py --view detector --repeat 13 --source all --boards 48 --format json
python3 src/limit48.py --view splits --repeat 13 --source all --boards 48 --split extra_even
python3 src/limit48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3
python3 src/limit48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3 --pilot 5 9 5
```

The batch uses the previous [Python 3.12 environment](../../requirements-within48.txt). Training, live comparison and batch replay require the original measurement matrices. This run added `--cache` to those three commands. Use an unused path for refit.json. Refit coefficients matched byte for byte. The CLI and batch agreed on protection and alarms for 316 measured schedules. The largest absolute difference in the point and endpoints was 1.78 × 10⁻¹⁵ pp. The audit and tests can use the included tables without the raw matrices.

```sh
shasum -a 256 -c validation/limit48.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 src/limit48_fit.py --workers 3 --output refit.json
cmp validation/limit48.json refit.json
python3 src/limit48_livecheck.py
python3 src/limit48_batch.py --workers 9
python3 src/limit48_audit.py
python3 -m unittest discover -s tests -p test_limit48.py
```
