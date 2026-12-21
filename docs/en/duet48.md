# Separate alert and margin decisions at 48 boards

[Korean edition](../ko/duet48.md) · [Protocol](validation/DUET48_PLAN.md) · [Methods](../../METHODS.md) · [Tables](../../results/duet48/)

**Mean interval width fell in every one of the 592 fresh 48-board cells.** Relative to gate48, the reduction averaged 4.25% overall at 48 and 10.41% in the 160 previously wider cells. Cost and RMSE were unchanged. The lowest coverage by stopping decision was 96.12% and the lowest adjusted bound was 95.81%.

We recovered 7,842 of the previous 7,871 cut losses. Further compression created losses on other samples. At 48 on fresh draws, 8,320 misses were recovered and 38,038 new losses occurred. Mean coverage fell from 98.1535% to 98.0280% while the minimum rose from 96.1350% to 96.3350%.

## Why 160 conditions got wider

The [previous experiment](gate48.md) used two different comparisons. The 160 are **cells** in stream 6 where gate48 was wider on average than upper48. The 7,871 are individual **assignments** in stream 5 where gate_only covered the reference and gate48 lost coverage after further compression.

The 160 cells coincide exactly with 20 windows omitting the first record, two frames and four targets. Suppression restored the lower margin and increased mean width from 0.41818 to 0.43934 pp. Only assignments without a signal qualified for further cuts. Those cuts removed just 0.00406 pp, leaving 0.43528 pp with mean coverage of 99.732%.

The signal fired on 57.34% of assignments versus 4.12% in [windows sharing eight records](../../results/duet48/neighbours.csv). Within each affected cell we first averaged its one or nine neighbours that included the first record, then averaged across the 160 cells. The 864 pairs reuse boards and records. This comparison cannot isolate the causal effect of the first record from the effect of replacing another record. Membership was used for evaluation only.

## Why the cuts lost 7,871 intervals

| Stream 5 at 48 boards | Lower endpoint too high | Upper endpoint too low | Total |
| --- | ---: | ---: | ---: |
| 160 wider cells | 4,057 | 0 | 4,057 |
| Other 432 cells | 2 | 3,812 | 3,814 |
| All | 4,059 | 3,812 | 7,871 |

With no original signal, the old rule removed 5% of the lower margin for a standardized median of at least 0.1 and 18.75% of the upper margin below that threshold. The 57-board frame accounted for 7,566 cases (96.1%). Windows `new_36` through `new_43` accounted for 2,728 of the 3,812 upper losses.

Of 4,059 lower losses, 3,577 included all three top boards. Just two showed a large peak record offset under the new definition. For 3,512 of the 3,812 upper losses, the standardized median was at least 0.075 but below 0.1. A fixed upper cut immediately below the threshold accounted for most of these losses.

In stream 6, the observed share of variation explained by groups averaged 42.88% for the 160 cells and 17.28% elsewhere. Standardized peak record offsets averaged 0.085 and 0.543 respectively. These features allow the rule to respond to the sample without looking up the window or source.

## Two decisions based on measurements

The change applies only at 48 paid boards when the existing group diagnostics are available. Scheduling, reservations, point estimation and results at smaller counts stay fixed.

1. **Decide whether to apply the signal.** Require group means to explain at least 55% of observed score variation and the peak mean record offset on fully measured boards to reach at least 0.20 standard deviations. An applied signal adds to the upper margin only.
2. **Choose the side and amount of compression.** Separately use the standardized median, peak offset and the fraction of boards agreeing in sign. A pronounced peak can trigger a lower cut. A small peak with limited agreement can trigger an upper cut. Neither margin is cut when the median is at least 0.075 but below 0.1. The [methods](../../METHODS.md) give the exact regions and caps.

Upper protection and a lower cut can coincide on one assignment. Upper protection and an upper cut are mutually exclusive. The two decisions are computed separately without assuming statistical independence.

## Matched results

We took the 160 combinations of frame, window and target from stream 6 and reused those identities in every other stream. The [loss ledger](../../results/duet48/losses.csv) counts only mixed paid 48 assignments. Each stream has 40,000 assignments in each of 592 cells, or 23,680,000 in total.

| Stream | Previous cut losses | Of those restored | Remaining | All gains | New losses | Net hits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 7,871 | 7,842 | 29 | 8,272 | 38,162 | -29,890 |
| 6 | 8,023 | 7,994 | 29 | 8,379 | 38,056 | -29,677 |
| 7 | 7,954 | 7,930 | 24 | 8,320 | 38,038 | -29,718 |

Restored counts refer to losses directly caused by the earlier cuts. All gains include every previous gate48 miss that was covered by duet48. These counts overlap. Of the 6,984 cases previously recovered by gate48, 6,984 remain covered.

### Separate changes on fresh assignments at 48

In the [stream 7 comparison](../../results/duet48/cohorts.csv), gate_only disables the old alert without further cuts. The immediate baseline is gate48. The alert_only arm changes only the alert, trim_only changes only the cuts, and duet48 applies both.

| Method | Mean width (pp) | Coverage (%) | Minimum (%) | Adjusted minimum (%) |
| --- | ---: | ---: | ---: | ---: |
| upper48 | 0.57259 | 98.1680 | 96.3450 | 95.9489 |
| gate_only | 0.57990 | 98.1871 | 96.3350 | 95.9385 |
| gate48 | 0.55372 | 98.1535 | 96.1350 | 95.7288 |
| alert_only | 0.55372 | 98.1551 | 96.1350 | 95.7288 |
| trim_only | 0.53019 | 98.0264 | 96.3350 | 95.9385 |
| duet48 | 0.53019 | 98.0280 | 96.3350 | 95.9385 |

Changing only the alert recovered 390 intervals. Adding the alert after the new cuts recovered 390. Alert and lower compression coincided 27,257 times. The alert added 0.0000028 pp to mean width, below the displayed precision. The change in coverage at 48 was -0.12550 pp with a paired assignment standard error of 0.00091 pp.

The [detector](../../results/duet48/detector.csv) applied 37,204 out of 4,525,657 original signals at 48. Precision was 72.00% and recall was 5.18%. The gate48 baseline abstained on all signals at 48, with undefined precision and zero recall. All 688 applied signals in legacy51 were false positives because the quotas always include at least two of the top three boards in this frame at 48. Across counts, precision changed from 63.56% to 63.58% and recall from 49.91% to 50.07%.

### Width and excess coverage

Arrows show gate48 followed by duet48. Wider cells compare with gate48.

| 48-board cells | Mean width (pp) | Reduction (%) | Mean coverage (%) | Wider cells |
| --- | ---: | ---: | ---: | ---: |
| 160 | 0.43526 → 0.38996 | 10.41 | 99.734 → 99.503 | 0 |
| 432 | 0.59759 → 0.58213 | 2.59 | 97.568 → 97.482 | 0 |
| 592 | 0.55372 → 0.53019 | 4.25 | 98.154 → 98.028 | 0 |

Of the original 160 cells, 0 also exceeded the earlier upper48 width. Across 1,632 mixed paid cells, mean width changed from 0.80242 to 0.79388 pp, coverage from 98.1128% to 98.0673%, and excess over 95% from 3.1128 to 3.0673 pp. The number of cells at or above 99% coverage went from 249 to 240. The [comparisons](../../results/duet48/changes.csv) weight each cell equally.

### Minimum coverage by decision and paid count

The [complete results](../../results/duet48/cells.csv) cover 1,789 reachable decision cells and 1,640 paid cells across all frames. A paid count of 30 arises only from reservations. Minima are taken separately by column.

| Count | Decision cells | Minimum (%) | Lower (%) | Paid cells | Minimum (%) | Lower (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 604 | 96.1200 | 95.8130 | 302 | 96.1200 | 95.8130 |
| 30 | — | — | — | 151 | 96.3300 | 96.0308 |
| 36 | 593 | 96.5850 | 96.2010 | 595 | 96.4525 | 96.0618 |
| 48 | 592 | 96.3350 | 95.9385 | 592 | 96.3350 | 95.9385 |

Across all 752 natural stopping cells, the lowest observed coverage was 96.1700% with a minimum adjusted lower bound of 95.7221%. Mean width in the 596 mixed natural cells changed from 0.86302 to 0.85482 pp.

### Cost and point estimates

[Costs](../../results/duet48/savings.csv) come from ordinary assignments with a maximum of 48 boards. Cell counts, mean RMSE and mean width cover paid events across all windows. Board counts, record counts and savings come from natural stopping on the original raw windows. Always using 48 boards under the same reservations costs 315 records on average across targets.

| Frame | Cells | Shared RMSE (pp) | Mean width (pp) | Boards | Records | Saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.19467 | 0.79404 → 0.78445 | 34.96 | 275.89 | 12.42 |
| mix57 | 814 | 0.20613 | 0.81372 → 0.80620 | 34.92 | 275.75 | 12.46 |
| mix66 | 4 | 0.04383 | 0.20685 → 0.20685 | 28.50 | 256.50 | 18.57 |
| m3 | 8 | 0.02196 | 0.09941 → 0.09941 | 28.50 | 256.50 | 18.57 |

All 5,016 pairs of bills and 27,848 supported pairs of outcomes matched on cost and point errors respectively. Intervals for paid counts below 48, single-group M3 and the two small censuses were unchanged. Previous RMSE gains were retained with no further reduction.

### Residual losses and replay

- All 29 remaining stream 5 cases came from the other 432 cells. Two were lower and 27 were upper losses. In addition to recovering 7,842 cases in this stream, we incurred 38,162 new losses on other assignments.
- New stream 7 losses comprised 144 lower and 37,894 upper misses. All 18,938 in the 160-cell cohort were upper misses. Minimum coverage in this cohort was 98.72% and mean coverage remained near 99.50%. Among the other 432 cells, mix57 new_40 at 0.2 pp had the lowest coverage at 48.
- Hit counts were preserved for the [previous eight cases](../../results/duet48/events.csv). In [2,240 historically wider rows](../../results/duet48/widths.csv), mean width fell from 0.57415 to 0.55347 pp with no rows wider than gate48. The historical count includes overlapping decision and paid rows. Across 23,667 supported historical rows, the lowest observed coverage was 95.950% and the lowest adjusted bound was 95.045%.

## Scope

We rebuilt streams 0–6 with their original correction families. Development used the first 5,000 draws per mixed paid 48 cell from stream 5 and 19 older stopping cells with low adjusted lower bounds. After [locking the model and protocol](https://github.com/Kowntaewook/sram-puf-cli/commit/f42b1d0e7e73fef3eb3e5a3501cfaf9139b9790b), a synthetic case gave different decisions for 0.25 and 0.2499999999999969. We stopped the first run before it produced tables, [aligned the boundary handling](https://github.com/Kowntaewook/sram-puf-cli/commit/a09684b11d9643bc870a29e864329031f7808dab) and restarted all draws. The next change [exposed two reporting options](https://github.com/Kowntaewook/sram-puf-cli/commit/b326fd5a7e09c2c719c89ff00a22559fb5340b9c).

Stream 7 uses 299 seeds disjoint from earlier streams. Ordinary rows use 20,000 assignments each. Each reachable conditional event has 40,000 draws. Identical stopping and paid events share draws. Paid 36 at a target of 0.2 pp samples the union of decisions 24 and 36 separately in their natural proportions. One-sided Wilson lower bounds use Bonferroni adjustment per frame and method over all planned windows and both conditional views, including unreachable cases. Natural stopping has its own family.

The same boards and overlapping records were reused. The paired standard errors quantify randomization uncertainty conditional on these frames. Coverage on new devices and production lots remains unverified.

## CLI and reproduction

Reports and live calculations use the Python standard library. Pilot scores below are illustrative.

```sh
python3 src/duet48.py --view summary --repeat 7 --source mixed --group paid --stop all
python3 src/duet48.py --view summary --repeat 7 --source all --group stops --method duet48
python3 src/duet48.py --view cohorts --repeat 7 --source all --cohort wider160 --format json
python3 src/duet48.py --view neighbours --repeat 6 --source mix57 --scenario auth_0.50 --target 0.2
python3 src/duet48.py --view losses --repeat 5 --source all --cohort wider160 --format json
python3 src/duet48.py --view detector --repeat 7 --source all --boards 48 --format json
python3 src/duet48.py --view savings --repeat 7 --method duet48 --phase raw
python3 src/duet48.py --schedule --sizes 12 7 10 22 --target 0.4 --seed 13
python3 src/duet48.py --schedule --sizes 12 7 10 22 --target 0.4 --seed 13 --pilot 5.1 14.1 14.1
```

Fill `pairs_pct` in request order using the [existing input format](gate48.md) and replace `--schedule` and `--pilot` with `--input measured.json`. Record positions must align across boards with nine observations. The original and applied flags are `raw_alert` and `upper_alert`. The `lower_cut` and `upper_cut` fractions refer to the respective distances from the point estimate to the bounds.

Full replay requires the original verified inputs and dependencies. We added `--cache` to the batch command after checking the existing pair matrices. The table audit does not need raw measurements.

```sh
shasum -a 256 -c validation/duet48.sha256
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/duet48_batch.py --workers 9
python3 src/duet48_audit.py
python3 -m unittest discover -s tests -p test_duet48.py
```
