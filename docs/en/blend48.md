# Controlling excess coverage on mixed and low-variance frames

[Korean edition](../ko/blend48.md) · [Previous comparison](radius48.md) · [Protocol](validation/BLEND48_PLAN.md) · [Equations](../../METHODS.md) · [All tables](../../results/blend48/)

**With the same observations, mean width fell by 6.10% and 34.06% on the two mixed frames.** On fresh assignments, all 1,789 reachable decision cells and 1,640 paid cells cleared 95% for both observed coverage and adjusted lower limits. All six prior lower-limit misses cleared the threshold in the original draws. Two other stop-24 events fell below it in that replay.

## Why did mean coverage exceed 99%?

The estimand is the mean bit mismatch rate across the specified entries and all 36 pairs of nine boots. Sampling by source and weighting by group size reduces variation from chance changes in source proportions. To guard against small estimated group variances, radius48 used a pooled variance floor and increased the multiplier. Pooling includes differences in group means and can reintroduce part of the variation already controlled by stratification.

[Decomposing the sum of squares of full entry scores](../../results/blend48/spread.csv) on the original windows gives mean between-group shares of 27.72% for legacy51 and 33.12% for mix57, and 65.92% on the single mix66 window. We assessed effects on width separately.

- **Mix66** still averaged 99.89% paid coverage in the first replay after removing only the supplementary multiplier. Removing only the pooled floor while retaining the old multiplier gave 97.32%. The floor mattered more here.
- **Mix57** reached minima of 92.86% and 88.18% under the same two comparisons. Apparent group separation can arise when a sample misses highly variable entries.
- **M3** had a mean cross-entry standard deviation of 0.1222 pp. The variance terms agree within a single group and the previous minimum had limited slack. Complete readings use 99% of the previous half-width.

Blend48 compares typical group dispersion with overall spread. With complete nine-boot readings and substantial typical dispersion within groups, it reduces the pooled excess and the extra multiplier. It also checks separation among group means after excluding the most variable group. When this evidence is weak and the sampling fraction is high it retains a margin. The live calculator uses only current observations and the group layout. Coefficients are empirical.

## Why did six adjusted lower limits miss?

[All six original rows](../../results/blend48/misses.csv) used legacy51 and target 0.2 pp. A stop at 24 still uses 36 boards due to reservations. All 36 had nine readings each, so the short-reading error term was zero. At least 5,764 hits in 6,000 draws were needed for an adjusted lower limit of 95%. The observed rates cleared 95% but fell 1 to 17 hits short of the adjusted requirement.

[Eight related windows](../../results/blend48/neighbours.csv) share ranks 1 and 20 and seven of 11–18. In the earlier separate 40,000-draw check, paid-36 RMSE was 15.4% higher than on the other 42 windows, while width increased only 8.8%. Mean coverage fell from 97.52% to 96.41%. Limited margin, Monte Carlo variation and multiplicity adjustment combined in these cases.

[Retrospective analysis](../../results/blend48/diagnosis.csv) labelled the top 5% of reference scores, three entries. Of 1,459 misses in the original 36,000 draws, 1,373 occurred when at most one of the three appeared. Blend48 reduced misses in that subset to 969. When all three appeared, misses rose from 86 to 176. These rankings are available only for diagnosis.

| Window | Stream | Count | Hits short | Matched lower limits (%) | Fresh lower limit (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| new_36 | 3 | 24 | 2 | 94.97 → 95.96 | 96.93 |
| new_38 | 2 | 36 | 1 | 94.9965 → 95.82 | 96.52 |
| new_39 | 2 | 36 | 3 | 94.96 → 95.85 | 96.67 |
| new_40 | 3 | 36 | 17 | 94.70 → 95.80 | 96.75 |
| new_41 | 2 | 36 | 12 | 94.79 → 95.72 | 96.64 |
| new_41 | 3 | 36 | 8 | 94.87 → 95.98 | 96.64 |

The first row uses decision count and the others use paid count. The fresh event for new_41 was evaluated once. The [full table](../../results/blend48/cells.csv) also shows **two new lower-limit misses** in stream 3 at count 24, new_39 at 0.5 pp and new_40 at 0.4 pp. The same events appear in both views, making four rows. Observed coverage was 95.95% and 95.65%. Decision lower limits were 94.88% and 94.55%. Fresh limits were 96.07% and 95.83%. The previous method also passed on these two fresh events.

## Fresh randomization

[Stream 4 on original windows](../../results/blend48/overall.csv) weights paid cells equally. Arrows run from radius48 to blend48. The last two sources have fewer than 48 entries and use all units, so only natural results are available.

| Frame | Mean width (pp) | Reduction (%) | Mean coverage (%) | Shared RMSE (pp) |
| --- | ---: | ---: | ---: | ---: |
| legacy51 | 0.85310 → 0.84182 | 1.32 | 98.880 → 98.798 | 0.16640 |
| mix57 | 0.96415 → 0.90535 | 6.10 | 99.316 → 98.900 | 0.17862 |
| mix66 | 0.34856 → 0.22985 | 34.06 | 99.953 → 98.407 | 0.04382 |
| M3 | 0.10047 → 0.09946 | 1.00 | 96.599 → 96.440 | 0.02197 |
| SCuM | 0.02019 → 0.01933 | 4.26 | 97.572 → 96.944 | 0.00432 |
| L-PoPI | 0.31815 → 0.30462 | 4.26 | 97.286 → 96.652 | 0.06823 |

The following minima (%) include the 50 additional combinations in stream 4. Count 30 arises only through reservations. Paid 36 at target 0.2 pp uses a separate sample of the union in its natural proportions. Neither M3 nor mix66 reached stop 48, and mix66 had only four reachable paid cells.

| Count | Decision cells | Observed | Adjusted lower | Paid cells | Observed | Adjusted lower |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 604 | 96.200 | 95.797 | 302 | 96.200 | 95.797 |
| 30 | — | — | — | 151 | 96.508 | 96.120 |
| 36 | 593 | 96.600 | 96.217 | 595 | 96.475 | 96.177 |
| 48 | 592 | 96.518 | 96.130 | 592 | 96.518 | 96.130 |

On 50 additional combinations, mix57 paid width declined 5.59% while mean coverage fell from 98.77% to 98.24%. For legacy51 additional windows, decision width fell 1.54% but mean decision coverage rose slightly from 97.852% to 97.883%. Across [all streams](../../results/blend48/changes.csv), mean width decreased in 13,065 of 15,305 evaluable rows and increased in 2,240. All observed rates were at least 95%. Absolute bias and RMSE were identical within every pair.

[Costs](../../results/blend48/savings.csv) use ordinary assignments only. All 2,760 comparisons matched. Over the first 20 windows in stream 4, legacy51 averaged 34.96 boards and 275.89 records, and mix57 averaged 34.91 boards and 275.73 records. These saved 12.41% and 12.47% against the fixed 48-board average of 315 records. Mix66 and M3 each averaged 28.50 boards and 256.50 records, saving 18.57%. The maximum was 48 boards.

## Scope and reproduction

We [froze the rule and protocol](https://github.com/Kowntaewook/sram-puf-cli/commit/6d72d11142976dda80b247af4f0ad7cd0074e146). During review, roundoff changed the treatment of constant groups in a tie for the largest variance. We [aligned the two implementations](https://github.com/Kowntaewook/sram-puf-cli/commit/84771b31524778c72cc30bfcf5026d6be6a37761) and reran the complete batch. All four output tables were byte-identical.

Streams 0–3 reproduce earlier assignments and correction families. Stream 4 uses 20,000 ordinary draws per window and target and 40,000 draws for each reachable conditional event. Identical events share draws. We applied Bonferroni correction to one-sided Wilson limits across all windows and both conditional views per source and method. This gives 1,702 planned cells on each of the two 74-window conditional frames. Natural stopping is separate. Streams were never pooled. Reusing the same hardware and records limits the interpretation to randomization uncertainty on fixed inputs. Results cannot guarantee 95% coverage on new devices.

Table queries and the live calculator use the standard library. Pilot values 2, 3 and 5 are illustrative.

```sh
python3 src/blend48.py --panel check --method blend48 --group paid --stop all
python3 src/blend48.py --panel check_extra --method blend48 --group stops
python3 src/blend48.py --view misses
python3 src/blend48.py --view diagnosis --scenario new_40
python3 src/blend48.py --view neighbours
python3 src/blend48.py --view savings --repeat 4 --phase raw --method blend48
python3 src/blend48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19
python3 src/blend48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19 --pilot 2 3 5
```

Follow the [previous input convention](radius48.md) and fill each schedule row with requested percentages in `pairs_pct`. Replace `--schedule` and `--pilot` by `--input measured.json`. Full regeneration requires the previous report's inputs and dependencies. This run added `--cache` to the batch and audit commands with hash-verified local matrices. With original sources prepared, use the commands below.

```sh
shasum -a 256 -c validation/blend48.sha256
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/blend48_batch.py --workers 5
python3 src/blend48_audit.py
python3 -m unittest discover -s tests -p test_blend48.py
```
