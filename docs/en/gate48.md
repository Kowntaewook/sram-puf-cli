# Choosing the upper-tail alert by measured board count

[Korean edition](../ko/gate48.md) · [Protocol](validation/GATE48_PLAN.md) · [Methods](../../METHODS.md) · [Tables](../../results/gate48/)

**Mean width fell by 4.39% across 1,632 mixed paid cells at the same cost and RMSE.** On fresh assignments the lowest observed coverage by stopping decision was 96.0425%, with a minimum adjusted lower bound of 95.6319%. We suppressed alerts at 48 and separately narrowed intervals on eligible samples without an original signal. The latter change drove the width reduction.

## Why precision fell to 5.85% at 48 boards

The [previous rule](upper48.md) used the shape of the observed scores to signal a possible shortage of high-scoring boards. A high score means a higher mismatch rate between starts. After prediction, we rank the reference scores and label the sample sparse if it includes at most one member of the top 5%, rounding the size up and breaking ties by input order.

Stream 5 contained 592 mixed conditions at 48 boards with 40,000 assignments each. Only 517,118 of the 23,680,000 assignments (2.18%) were sparse. The signal fired 4,526,676 times (19.12%), with 264,812 true positives and 4,261,864 false positives. It missed 252,306 sparse assignments.

- **legacy51** leaves 1, 0, 1 and 1 boards out of the four groups. The top three all belong to the fourth group in 72 of 74 windows. The other two windows have one in the second group and two in the fourth. At least two top boards are always included. All 2,036,114 alerts here were false positives.
- **mix57** leaves more boards unmeasured. Averaging over feasible pilot triples and group quotas gives an [exact conditional probability](../../results/gate48/support.csv) of 4.3657% compared with 4.3676% observed. Precision within this frame was 10.63%. The remaining mixed frame, mix66, never reached 48.

Equal cell weighting gives an exact sparse probability of 2.1828% across the two frames conditional on reaching 48. This calculation does not model the operational frequency of reaching 48 or further restrict to eligible assignments. All observed 48-board assignments here were eligible.

## Where the 6,984 losses came from

We switched the signal off on the same samples. With f the fraction measured after excluding the three pilots, the original upper addition was 0.20(1 − f)² times the base half-width. At 48, this comes to 0.0781% in legacy51 and 0.5556% in mix57. On the lower side the rule removed 15% of the unguarded base margin regardless of count. All 6,984 losses occurred when this pushed the lower endpoint above the reference mean. The upper extension recovered 2,508 cases. A sparse sample and a missed interval are distinct outcomes.

The [post-hoc audit](../../results/gate48/detector.csv) found 0 sparse samples and 6,346 samples containing all three top boards among the 6,984 losses. The original alert recovered 221 intervals and lost 3,125 in legacy51. In mix57 it recovered 2,287 and lost 3,859.

## How the decision works

We fixed the enable list using the balance of recoveries and losses in stream 5. The policy uses the greater of the stopping decision and the full-reading reservation. For example, a decision of 24 with a target of 0.2 pp still requires 36 reserved boards.

| Measured boards | Original precision (%) | Recovered by alert | Lost to alert | New policy |
| ---: | ---: | ---: | ---: | --- |
| 24 | 85.86 | 52,070 | 7,357 | Apply |
| 30 | 71.71 | 19,959 | 4,034 | Apply |
| 36 | 46.59 | 39,925 | 16,821 | Apply |
| 48 | 5.85 | 2,508 | 6,984 | Suppress |

At 48 the original alert had positive net benefit in 354 cells, negative in 133 and zero in 105. Large losses in a subset outweighed the gains elsewhere. Suppressing alerts at 48 leaves applied precision undefined and recall at zero. The underlying signal remains available.

Suppression alone increases mean width. For eligible samples with no original signal we also reduce the upper margin by 18.75% when the standardized median is below 0.1. Otherwise we reduce the lower margin by 5% and, up to 30 boards, the upper margin by 10%. A suppressed signal still protects the interval from these additional cuts.

## Separating suppression from additional compression

These [changes at 48 boards](../../results/gate48/detector.csv) compare gate48 with upper48. A negative net count means fewer intervals contained the reference mean.

| Stream | Restored | Forgone | Lower cut losses | Upper cut losses | Net hits |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5 | 6,984 | 2,508 | 4,059 | 3,812 | -3,395 |
| 6 | 7,114 | 2,514 | 4,168 | 3,855 | -3,423 |

We restored all 6,984 historical losses. Suppression alone gave up 2,508 rescues for a net gain of 4,476. The cuts on other samples lost 7,871 intervals, leaving 3,395 fewer hits overall. On fresh assignments at 48, coverage fell by 0.01446 pp with a paired randomization standard error of 0.00056 pp.

## Fresh assignments

The [stream 6 summary](../../results/gate48/summary.csv) gives equal weight to each of 1,632 mixed paid cells, with 814 each from legacy51 and mix57 and four from mix66. Detector totals exclude the overlapping decision view.

| Method | Mean width (pp) | Coverage (%) | Excess (pp) | Minimum (%) | Lower misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| upper48 | 0.83924 | 98.169 | 3.169 | 96.343 | 0 |
| no_alert | 0.85248 | 98.047 | 3.047 | 95.963 | 0 |
| gate_only | 0.84189 | 98.176 | 3.176 | 96.323 | 0 |
| cuts_only | 0.79978 | 98.104 | 3.104 | 96.058 | 0 |
| gate48 | 0.80243 | 98.111 | 3.111 | 96.043 | 0 |

- `no_alert` disables every alert. `gate_only` suppresses alerts at 48. Both increased mean width compared with upper48.
- `cuts_only` retains the original alert while narrowing intervals on samples without a signal. This gave the shortest mean width. Disabling all alerts gave the lowest excess. The cuts alone retain false alarms and alert-induced losses at 48. Suppression in `gate48` costs 0.00265 pp in average width compared with cuts alone.
- Precision of alerts actually applied rose from 48.72% to 63.57%. Recall fell from 51.51% to 49.93% and the false-positive rate fell from 18.55% to 9.79%. The original signal had 5.83% precision at 48. The detector stayed fixed while the set of counts at which its signal was applied changed.

Coverage decreased in 1,078 paid cells and increased in 99. Among 65,280,000 assignments, 7,114 old misses were restored and 44,994 new losses occurred. The mean change was −0.05803 pp with a paired randomization standard error of 0.00035 pp. Across the 596 mixed natural stopping cells, mean width fell 4.70% from 0.90565 to 0.86307 pp and mean coverage fell from 98.077% to 98.007%.

### Width and coverage by measured count

Arrows show upper48 followed by gate48 in the [comparison](../../results/gate48/changes.csv).

| Paid boards | Cells | Mean width (pp) | Reduction (%) | Mean coverage (%) | Wider cells |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 | 298 | 1.28902 → 1.22024 | 5.34 | 98.373 → 98.285 | 0 |
| 30 | 149 | 0.98858 → 0.93186 | 5.74 | 97.633 → 97.533 | 0 |
| 36 | 593 | 0.84186 → 0.80821 | 4.00 | 98.201 → 98.125 | 0 |
| 48 | 592 | 0.57262 → 0.55374 | 3.30 | 98.168 → 98.153 | 160 |

Of the 1,632 conditions, 1,472 got narrower and **160 got wider**. All [wider cells](../../results/gate48/tradeoffs.csv) were at 48 boards, split evenly between legacy51 and mix57. The original signal fired on 57.34% of their assignments compared with 4.95% in the other 432 cells. Suppression expanded their mean width from 0.41818 to 0.43934 pp, leaving 0.43528 pp after cuts. Mean coverage rose from 99.687% to 99.732%, leaving substantial excess. This split is a descriptive analysis selected by outcome.

### Minimum coverage across all frames

All 1,789 reachable stopping decisions and 1,640 paid cells in the [detailed results](../../results/gate48/cells.csv) cleared 95% on observed coverage and adjusted lower bounds. A count of 30 arises only through reservations. The two views overlap.

| Boards | Decisions | Observed (%) | Lower (%) | Paid cells | Observed (%) | Lower (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 604 | 96.143 | 95.836 | 302 | 96.143 | 95.836 |
| 30 | — | — | — | 151 | 96.488 | 96.120 |
| 36 | 593 | 96.590 | 96.206 | 595 | 96.395 | 96.001 |
| 48 | 592 | 96.043 | 95.632 | 592 | 96.043 | 95.632 |

The minima are taken separately in each column. The lowest observed decision coverage occurred in mix57, new_37, at a target of 0.2 pp and a decision of 48. The 752 natural cells had minimum coverage of 96.110% and a minimum lower bound of 95.600%. One-sided Wilson bounds use a Bonferroni adjustment by frame and method over all planned windows and both conditional views. Natural stopping has a separate family. These bounds describe uncertainty in the simulated coverage rates.

### Cost and point estimation

[Costs](../../results/gate48/savings.csv) use ordinary assignments only. The first three numerical columns describe paid cells across all windows. The final three use natural stopping on the original raw windows. Savings compare with always using 48 boards under the same reservations, averaging 315 records across targets.

| Frame | Cells | Shared RMSE (pp) | Mean width (pp) | Boards | Records | Saved (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 814 | 0.19470 | 0.82650 → 0.79406 | 34.97 | 275.90 | 12.41 |
| mix57 | 814 | 0.20614 | 0.85503 → 0.81372 | 34.92 | 275.76 | 12.46 |
| mix66 | 4 | 0.04376 | 0.21659 → 0.20667 | 28.50 | 256.50 | 18.57 |
| m3 | 8 | 0.02201 | 0.09943 → 0.09943 | 28.50 | 256.50 | 18.57 |

We matched 4,264 pairs of bills and 23,667 supported pairs of outcomes. The cap was 48, with identical costs, absolute bias and RMSE to upper48. The previous [sampling improvement in RMSE](flex48.md) carries over. The interval change itself does not further reduce RMSE. Mean mixed paid RMSE was 0.20004 pp for both methods. Single-group M3 and the small SCuM and LPoPi censuses retained their earlier intervals. The latter two had mean natural coverage of 96.826% and 96.703% respectively.

### Previously difficult cases

All 19,486 supported rows in streams 0–5 passed on observed coverage and adjusted lower bounds. This includes the [earlier six rows and both 24-board events](../../results/gate48/events.csv). Each early event had 5,808 hits out of 6,000, above the required 5,764. All [2,240 previously wider rows](../../results/gate48/widths.csv) remained at or below radius48. Their mean width fell from 0.59142 to 0.57415 pp, with 198 rows wider than upper48. This historical count includes overlapping decision and paid rows.

## Scope and reproduction

We replayed 19,750 previous comparator rows from streams 0–5 under the [locked rule and protocol](https://github.com/Kowntaewook/sram-puf-cli/commit/75af148c5c6fa87a1114499524ffa5a7e0d8ee5c). Stream 6 uses 299 seeds disjoint from the earlier streams. Each target and window has 20,000 ordinary assignments for natural stopping and costs, plus 40,000 per reachable conditional event. Identical events share samples. The paid 36 union at 0.2 pp is sampled separately with its natural proportions of decisions 24 and 36. This reuses the same devices and overlapping records. The result cannot guarantee 95% coverage on new devices or production lots.

Reports and live calculations use the standard library. The pilot scores illustrate the input format.

```sh
python3 src/gate48.py --view summary --repeat 6 --source mixed --group paid --stop all
python3 src/gate48.py --view summary --repeat 6 --source all --method gate48 --group stops
python3 src/gate48.py --view detector --source all --boards 48 --format json
python3 src/gate48.py --view changes --repeat 6 --group paid --source mixed
python3 src/gate48.py --view savings --repeat 6 --method gate48 --phase raw
python3 src/gate48.py --view events
python3 src/gate48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19
python3 src/gate48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19 --pilot 2 3 5
```

Fill `pairs_pct` in the requested order using the [existing format](blend48.md) and replace `--schedule` and `--pilot` with `--input measured.json`. The fields `raw_alert`, `alert_enabled` and `upper_alert` give the original signal, whether policy allows its use, and whether the rule applied it. Both signal fields are null when ineligible.

Replaying measurements requires the [original inputs and dependencies](upper48.md). We added `--cache` to the batch and support commands to use hash-checked pair matrices. The table audit runs without raw measurements.

```sh
shasum -a 256 -c validation/gate48.sha256
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/gate48_batch.py --workers 8
python3 src/gate48_support.py
python3 src/gate48_audit.py
python3 -m unittest discover -s tests -p test_gate48.py
```
