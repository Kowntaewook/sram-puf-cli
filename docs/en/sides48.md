# Balancing lower and upper misses at 48 boards

[Korean edition](../ko/sides48.md) · [Plan](validation/SIDES48_PLAN.md) · [Methods](../../METHODS.md) · [Results](../../results/sides48/)

**Mean interval width fell in all 592 cells at 48 boards on fresh assignments.** The reduction was 6.04% overall and 12.45% on sparse draws. The lowest observed coverage by stopping count was 96.23% overall and 96.14% on sparse draws. Measurements, point errors and alarm decisions stayed the same. Pooled sparse coverage at 48 boards remained high at 99.68%, and the gap between lower and upper miss rates grew in 225 of 296 sparse cells.

## Why 128,369 new lower misses coexisted with 99.90% sparse coverage

The reference is the mean bit mismatch percentage over all boards and all 36 pairs of nine records per board. A lower miss places the reference below the lower endpoint. An upper miss places it above the upper endpoint. A sparse draw includes at most one member of the highest-scoring 5% of boards, rounding the group size up and resolving ties in the original order. We assign this label after prediction and include draws without alarms.

**The two figures describe different populations.** On stream 10, [recover48](recover48.md) covered the reference and [tailfit48](tailfit48.md) missed it on the lower side in 128,369 of 23,680,000 paid 48-board assignments. Only 49 of those losses were sparse. Including preexisting misses, tailfit48 had 131,086 lower and 55,650 upper misses. The direction reversed on 517,296 sparse draws with 53 lower and 464 upper misses.

### When estimates exceeded the available lower margin

The previous rule reduced the base lower coefficient from 1.10 to 0.75 or 0.50 standard errors. The smaller coefficient of 0.50 applied in 116,092 of the 128,369 losses. The point estimate stayed fixed. Losses occurred in 578 of 592 cells. Of these losses, 80,778 came from legacy51 and 40,978 from the 0.2 pp target. These categories overlap.

After prediction we held the sampled boards and weights fixed and recomputed the estimate using all nine readings. Among these losses, board selection raised the estimate by an average 0.07808 pp and using only three readings on some boards raised it by another 0.10832 pp. The combined mean error of 0.18640 pp exceeded the lower margin after it fell from 0.25491 to 0.17017 pp. Both errors were positive in 100,632 cases (78.39%). These averages are conditional on the selected losses.

In the [loss audit](../../results/sides48/losses.csv), wider160 contains the cells whose width grew in stream 6. The rest belong to other432. We use that distinction only for reporting. The new rule adjusted the mean lower margin on the historical losses to 0.17757 pp and recovered 49,500 of them (38.56%).

| Group | Prior lower losses | Sparse losses | Reading error > 0 | Both > 0 | Recovered | Still missed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| wider160 | 11,155 | 27 | 8,645 | 8,173 | 5,560 | 5,595 |
| other432 | 117,214 | 22 | 97,151 | 92,459 | 43,940 | 73,274 |
| all | 128,369 | 49 | 105,796 | 100,632 | 49,500 | 78,869 |

### Upper protection was active even on most sparse draws without an alarm

Of the 517,296 sparse draws in stream 10, 507,596 (98.12%) received upper protection. Alarms appeared on 175,066 draws. A further 332,530 had protection without an alarm. The previous protected upper coefficient was 3.40. Removing just that protection lowered pooled sparse coverage from 99.9001% to 98.9731% and lost 4,795 draws. The basic interval already covered well above 95%. The [sparse table](../../results/sides48/sparse.csv) distinguishes pooled coverage from the previous equal-cell average of 99.8844%.

## Changes to the interval

- Adjust the two margins together using observed features when the residual model applies at 48 paid boards. On unprotected draws, cap the sum of coefficient increases at 0.10 standard errors. Retain 75% of the inherited floor on the lower margin.
- Protect the upper endpoint at a risk score of 0.02 and display an alert at 0.50. For protected draws, use record position effects and the conditional 98th percentile of the residual to set the upper margin. Keep at least 0.25 standard errors on each side before clipping endpoints to the 0–100% range.
- Fit the [coefficients](../../src/sides48.py) on 392,000 assignments from stream 10. Verify the [frozen files](../../validation/sides48.sha256) and evaluate on new assignments in stream 11. Refitting reproduced every rounded coefficient. After the initial freeze we separated the inherited and applied lower floors in the CLI display. The interval calculation stayed fixed.

## Balance and width on fresh assignments

The [gap](../../results/sides48/balance.csv) is the absolute difference between the lower and upper miss rates. The pooled gap uses counts summed across draws. The mean cell gap takes the absolute difference within each cell before averaging cells equally. The full comparison uses 40,000 draws per cell across 592 cells. The sparse comparison uses 515,356 draws from 296 mix57 cells. No sparse draws occurred in legacy51 at 48 boards.

| Draws | Method | Lower misses | Upper misses | Pooled gap (pp) | Mean cell gap (pp) | Largest gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| all | tailfit48 | 131,214 | 55,602 | 0.3193 | 0.5139 | 3.4375 |
| all | sides48 | 115,683 | 113,123 | 0.0108 | 0.5013 | 2.3950 |
| sparse | tailfit48 | 66 | 450 | 0.0745 | 0.1087 | 1.1913 |
| sparse | sides48 | 802 | 842 | 0.0078 | 0.2524 | 1.7223 |

Across all cells, the gap fell in 310, rose in 280 and stayed unchanged in two. **Among sparse cells it fell in 19, rose in 225 and stayed unchanged in 52.** In the 225 cells where the gap grew, 111 had more lower misses and 114 had more upper misses. Their differences partially canceled in the pooled result. The largest sparse gap came from mix57 window new_50 at the 0.5 pp target. Lower misses rose from four to 32 out of 1,858, with no upper misses. Changing the lower side alone also gave 32 misses. Of the 32, 30 received protection without an alarm.

[Protection bands](../../results/sides48/protection.csv) separate unprotected draws, protected draws without an alarm (quiet), and protected draws with an alarm (alert). Width is weighted by the number of sparse draws.

| Risk band | Sparse draws | Old coverage (%) | New coverage (%) | Old width (pp) | New width (pp) | New lower misses | New upper misses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| unprotected | 9,747 | 99.1382 | 98.0609 | 0.27727 | 0.25402 | 1 | 188 |
| quiet | 331,426 | 99.9243 | 99.6606 | 0.65025 | 0.55491 | 768 | 357 |
| alert | 174,183 | 99.8961 | 99.8105 | 0.61716 | 0.56710 | 33 | 297 |
| all | 515,356 | 99.8999 | 99.6810 | 0.63201 | 0.55334 | 802 | 842 |

In the [paired counts](../../results/sides48/losses.csv), a gain means tailfit48 missed and sides48 covered. Losses reverse the comparison. Each paid 48-board draw appears once per stream.

| Stream | Old upper misses | New upper misses | Old lower misses | New lower misses | Gained | Lost above | Lost below |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 55,650 | 112,849 | 131,086 | 115,391 | 50,374 | 58,073 | 33,805 |
| 11 | 55,602 | 113,123 | 131,214 | 115,683 | 50,242 | 58,386 | 33,846 |

Stream 11 had 15,531 fewer lower misses and 57,521 more upper misses. The 92,232 new losses and 50,242 gains yielded 41,990 additional misses. The coverage change was −0.1773 pp with a paired Monte Carlo standard error of 0.0016 pp. Sparse draws had two gains and 1,130 new losses.

### Changing one endpoint or removing protection

Among the [controls](../../results/sides48/summary.csv), lower_only and upper_only change just the indicated endpoint. The no_buffer control removes only upper protection from tailfit48. The keep_buffer control uses the new rule with the previous upper endpoint on protected draws. The last column counts cells with observed coverage below 95% over all draws.

| Method | Mean width (pp) | Mean coverage (%) | Min (%) | Cells ≥99% | Sparse min (%) | Cells <95% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| recover48 | 0.40691 | 99.4997 | 97.2275 | 516 | 98.7386 | 0 |
| tailfit48 | 0.29893 | 99.2111 | 96.4075 | 405 | 98.8087 | 0 |
| lower_only | 0.29358 | 99.2767 | 97.3900 | 497 | 98.2777 | 0 |
| upper_only | 0.28624 | 98.9682 | 96.3475 | 309 | 98.3882 | 0 |
| no_buffer | 0.27508 | 99.1570 | 96.4075 | 389 | 96.9166 | 0 |
| keep_buffer | 0.28711 | 99.0366 | 97.3300 | 367 | 98.2777 | 0 |
| sides48 | 0.28089 | 99.0338 | 97.3300 | 367 | 98.2777 | 0 |

Removing the old protection gave minimum observed sparse coverage of 96.9166%, but the adjusted lower bound fell to 94.4046% and missed 95% in six cells. Compared with keep_buffer, sides48 reduced mean width by 0.00622 pp and added 285 sparse misses. Mean coverage above the 95% target at 48 boards fell from 4.2111 pp for tailfit48 to 4.0338 pp.

## Coverage by count

The first three boards determine the stopping decision (stops) at 24, 36 or 48 boards. Full nine-reading reservations are 36, 30, 24 and 24 boards for the 0.2, 0.3, 0.4 and 0.5 pp targets. Paid count is the larger of the decision and reservation, at most 48. Identical events share draws across views. The 36-board paid union of two decisions at target 0.2 pp was sampled separately.

| View | Boards | Cells | Minimum (%) | Lower bound (%) | Sparse cells | Sparse pooled (%) | Sparse min (%) | Sparse bound (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stops | 24 | 604 | 96.2325 | 95.9296 | 596 | 99.4729 | 96.1424 | 95.6694 |
| stops | 36 | 593 | 97.1475 | 96.9004 | 593 | 99.8777 | 97.0158 | 96.3565 |
| stops | 48 | 592 | 97.3300 | 96.9866 | 296 | 99.6810 | 98.2777 | 96.4094 |
| paid | 24 | 302 | 96.2325 | 95.9296 | 298 | 99.5091 | 97.2221 | 96.8832 |
| paid | 30 | 151 | 96.3500 | 96.0515 | 149 | 99.0674 | 96.1424 | 95.6694 |
| paid | 36 | 595 | 96.5450 | 96.2540 | 593 | 99.8769 | 96.6581 | 96.0867 |
| paid | 48 | 592 | 97.3300 | 96.9866 | 296 | 99.6810 | 98.2777 | 96.4094 |

All 1,789 decision and 1,640 paid cells cleared 95%. So did all 1,485 decision and 1,336 paid cells with sparse draws in mixed frames. Bounds are minimum one-sided Wilson lower bounds with Bonferroni correction for planned cells across the two views per frame and method. We check sparse coverage separately using the observed sparse counts and omit empty denominators. The lowest observed rates overall and on sparse draws occurred at the 24-board decision in M3 at 0.4 pp and mix66 at 0.3 pp respectively. Across 752 separate natural stopping cells, the observed minimum was 96.0950% and the adjusted lower bound was 95.7383%.

## Alarms and measurement costs

[Alarm metrics](../../results/sides48/detector.csv) use the paid view of mixed frames. Both rules issue the same alarms on stream 11, so recall and precision agree. At 48 boards, 341,173 sparse draws received no alarm.

| Paid boards | Sparse draws | True positives | False positives | Recall (%) | Precision (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 7,365,919 | 6,368,554 | 167,075 | 86.46 | 97.44 |
| 30 | 2,680,334 | 2,170,306 | 74,134 | 80.97 | 96.70 |
| 36 | 6,081,239 | 4,279,555 | 684,510 | 70.37 | 86.21 |
| 48 | 515,356 | 174,183 | 92,070 | 33.80 | 65.42 |
| all | 16,642,848 | 12,992,598 | 1,017,789 | 78.07 | 92.74 |

[Cost](../../results/sides48/savings.csv) uses 20,000 natural assignments per original window and target. The last three columns show mean paid boards, records and record savings relative to always reading 48 boards with the same reservations, averaging 315 records. RMSE and width weight paid cells equally over all windows.

| Frame | Paid cells | RMSE (pp) | Old width (pp) | New width (pp) | Boards | Records | Saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.19465 | 0.45377 | 0.44945 | 34.96 | 275.89 | 12.42 |
| mix57 | 814 | 0.20611 | 0.52576 | 0.51696 | 34.91 | 275.74 | 12.47 |
| mix66 | 4 | 0.04370 | 0.20669 | 0.20669 | 28.50 | 256.50 | 18.57 |
| m3 | 8 | 0.02200 | 0.09943 | 0.09943 | 28.50 | 256.50 | 18.57 |

Across both streams, measurement counts and point errors matched in 1,504 cost pairs and 8,362 supported evaluation pairs. The 48-board mean RMSE was 0.13088 pp for both methods. Across 1,632 mixed paid cells mean width fell 1.34% from 0.48907 to 0.48252 pp, and excess coverage fell from 4.5240 to 4.4596 pp. Mean width under natural stopping fell 1.26% in mixed frames.

## Scope of validation

The [window comparison](../../results/sides48/splits.csv) separates the original 24 windows and 50 additional windows per frame. The 25 additional windows with odd suffixes entered the coefficient fit (extra_fit). The 25 with even suffixes stayed outside it (extra_outside).

| Window set | Cells | Old width (pp) | New width (pp) | Old coverage (%) | New coverage (%) | New minimum (%) | Sparse minimum (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| original | 192 | 0.27716 | 0.25430 | 99.2423 | 99.0990 | 97.3300 | 98.8400 |
| extra_fit | 200 | 0.31028 | 0.29486 | 99.1791 | 99.0043 | 97.8300 | 98.3882 |
| extra_outside | 200 | 0.30849 | 0.29244 | 99.2131 | 99.0006 | 97.7875 | 98.2777 |

Development included inspecting some assignments from every window, including windows excluded from fitting. We kept the rule fixed after stream 11. These assignments reuse boards and records. They cannot establish 95% coverage on a new device family, manufacturing lot or arbitrary distribution.

## CLI and reproduction

Reporting and live estimates use only the Python standard library. The pilot scores below illustrate the format. For measured inputs, keep the [existing record order](gate48.md) and replace the schedule and pilot flags with `--input measured.json`. When `adjusted_margins` is false the previous interval applies. For views containing target breakdowns, the aggregate row has `target=all`.

```sh
python3 src/sides48.py --view changes --repeat 11 --source mixed --group paid --stop 48
python3 src/sides48.py --view balance --repeat 11 --source all --cohort all --group sparse
python3 src/sides48.py --view losses --repeat 10 --source all --cohort all --format json
python3 src/sides48.py --view sparse --repeat 11 --source all --group stops --method sides48
python3 src/sides48.py --view protection --repeat 11 --source all --cohort all --method sides48 --band all
python3 src/sides48.py --view detector --repeat 11 --source all --boards 48 --format json
python3 src/sides48.py --view splits --repeat 11 --source all --boards 48 --split extra_outside
python3 src/sides48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3
python3 src/sides48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 3 --pilot 5 9 5
```

The [rebuild environment](../../requirements-sides48.txt) uses Python 3.12. Fitting and batch simulation require the source measurement matrices. This run added `--cache` to those two commands to use verified local matrices. The audit and tests can run from the included tables.

```sh
shasum -a 256 -c validation/sides48.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 src/sides48_fit.py --workers 2
python3 src/sides48_batch.py --workers 9
python3 src/sides48_audit.py
python3 -m unittest discover -s tests -p test_sides48.py
```
