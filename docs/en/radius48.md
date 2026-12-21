# Shorter intervals for the same measurement budget

[Korean edition](../ko/radius48.md) · [Previous comparison](flex48.md) · [Plan](validation/RADIUS48_PLAN.md) · [Precision check](validation/RADIUS48_PRECISION.md) · [Methods](../../METHODS.md) · [Tables](../../results/radius48/)

**The same observations gave 20.39% shorter intervals on the original 51 entries.** Mean coverage by paid count in the first replay fell from 99.38% to 98.88%, reducing excess above 95% from 4.38 to 3.88 percentage points (pp). The mixes of 57 and 66 entries still averaged over 99%.

## Why did mean width increase from 0.444 to 1.072 pp?

We changed one component at a time on [264 matched cells](../../results/radius48/decomposition.csv) in the first replay of the original 51 entries. Cells carry equal weight. Width is the difference between endpoints.

| Change in sequence | Mean width (pp) | Increment (pp) | Share of increase |
| --- | ---: | ---: | ---: |
| narrow with predetermined widths | 0.44364 | — | — |
| normal with observed standard error × 1.96 | 0.63183 | 0.18820 | 30% |
| no_pool with a larger multiplier for short readings | 0.92639 | 0.29456 | 47% |
| flex48 with a pooled variance floor | 1.07192 | 0.14553 | 23% |

The largest increment came from applying a multiplier of at least 2.65. Pooling can include differences in group means already accounted for by stratified allocation. Applying both that floor and a large multiplier added extra margin. These shares depend on the order of changes. The old fixed interval covered only 59.52% in [one condition](../../results/radius48/diagnosis.csv). In that same stream 1, first_with_late, target 0.3 pp, stop 36, switching from flex48 to radius48 reduced width from 1.386 to 0.986 pp and coverage from 98.62% to 97.42%. The new method covered the reference in 5,845 of 6,000 draws.

## When does the rule retain extra margin?

Keep the original schedule, point estimate and standard error. Let f be the fraction sampled after excluding the three pilot units. B and P denote the stratified and pooled variance terms. Start at 1.96 + 0.5(1−f)² and add the fraction √f × g of the difference to the old multiplier.

- Use g=1 when B is at most half of P or P is zero.
- Use g=0 when B reaches 75% of a positive P. Interpolate linearly between these thresholds.
- For fewer than 48 entries, keep all units and six pairs per unit. Reduce the multiplier from 3 to 2.35. A zero variance estimate is unresolved and counts as a miss.

With fresh assignments in stream 2 on legacy51, the base multiplier alone gave 0.759 pp mean width but only 198 of 288 stopping cells passed. Minimum coverage was 90.00%. Keeping g=1 gave 288 passes at 1.013 pp. Using the variance ratio gave 288 passes at 0.848 pp with minimum coverage of 96.55%.

## Matched results

[First replay, grouped by paid count](../../results/radius48/overall.csv). Arrows run from flex48 to radius48. Both methods have the same mean of cell-level RMSE values.

| Frame | Width (pp) | Reduction (%) | Coverage (%) | RMSE (pp) |
| --- | ---: | ---: | ---: | ---: |
| legacy51 | 1.0719 → 0.8533 | 20.39 | 99.3826 → 98.8791 | 0.16653 |
| mix57 | 1.1989 → 0.9644 | 19.56 | 99.7457 → 99.3125 | 0.17862 |
| M3 | 0.1151 → 0.1003 | 12.87 | 98.1021 → 96.5104 | 0.02201 |
| mix66 | 0.3816 → 0.3485 | 8.68 | 99.9833 → 99.9375 | 0.04392 |

[Costs](../../results/radius48/savings.csv) count only ordinary draws under natural stopping. On the original 20 windows of the first replay, legacy51 averaged 34.98 boards and 275.93 records. Mix57 averaged 34.91 boards and 275.74 records. These represent savings of 12.40% and 12.46% against the fixed 48-board design averaging 315 records under the same reservations. All draws stayed within 48 boards, with no additional measurements. The [2,008 cost comparisons](../../results/radius48/cost.csv) matched on both counts. In all [11,124 evaluable rows](../../results/radius48/cells.csv), including repeated draws and natural stopping, absolute bias and RMSE matched and mean width decreased.

## Minimum observed coverage by count

Each column gives the minimum percentage across two streams per row. Full measurement reservations can exceed the pilot decision. At target 0.2 pp, both the 24 and 36 decisions use 36 boards. The paid 36 evaluation reflects the relative frequencies of both events.

| Frame and evaluation | Stop 24 | Stop 36 | Stop 48 | Paid 24 | Paid 30 | Paid 36 | Paid 48 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| legacy51 · replay | 96.93 | 96.98 | 96.93 | 97.85 | 97.20 | 96.53 | 96.93 |
| legacy51 · fresh | 96.70 | 96.55 | 96.81 | 97.62 | 96.70 | 96.75 | 96.81 |
| legacy51 · new_windows | 96.03 | 96.15 | 96.28 | 96.52 | 96.47 | 95.78 | 96.28 |
| mix57 · replay | 97.95 | 98.00 | 97.58 | 99.08 | 98.13 | 98.08 | 97.58 |
| mix57 · fresh | 97.95 | 98.05 | 97.54 | 99.05 | 98.10 | 98.07 | 97.54 |
| mix57 · new_windows | 97.17 | 97.50 | 96.88 | 98.60 | 97.25 | 97.42 | 96.88 |

On the original 24 windows, replay (0 and 1) and fresh assignments (2 and 3) cleared both observed and adjusted lower thresholds for all 288 decision cells and 264 paid cells per frame per stream. On 50 additional combinations (new_windows), all 600 decision cells and 550 paid cells per stream cleared the observed threshold. Mean width by paid count fell by about 24.6% on legacy51 and 23.8% on mix57 for these combinations.

### Adjusted lower limits below 95%

The main comparison used one-sided Wilson limits with Bonferroni correction over all planned cells per frame, method, phase, view and stream. All **six misses across five distinct conditions** occurred at target 0.2 pp on the additional legacy51 windows. Stop 24 missed on new_36 in stream 3. Paid 36 missed on new_38, 39 and 41 in stream 2 and new_40 and 41 in stream 3. Minimum observed coverage was 95.78% and the minimum adjusted lower limit was 94.70%.

We then [specified a secondary check](https://github.com/Kowntaewook/sram-puf-cli/commit/f681fe657318c2533c79ab349c589ef48c012d0e) and sampled all 50 combinations again with unchanged coefficients. Each of 650 distinct events received 40,000 assignments, shared across views for identical events. With [joint adjustment over 1,150 cells](../../results/radius48/precision.csv), minimum observed coverage was 96.175% and the minimum lower limit was 95.781%. This post hoc run reduces Monte Carlo uncertainty. We retained the six original misses and kept both runs separate.

## Scope and reproduction

The reference is the mean mismatch rate across the specified entries and all 36 pairs of nine records. We explored coefficients using previous tables and nine legacy51 windows including held, then [froze the rule](https://github.com/Kowntaewook/sram-puf-cli/commit/53fda7e5c41ad01edf8bedc0968ca247b0dbc5b3). We used 20,000 ordinary assignments per window and target, enumerating all pilot triples. Early decisions received 6,000 conditional assignments each. Stop 48 received 6,000 conditional draws when fewer than 3,000 ordinary assignments qualified.

Mix57 reuses 41 earlier entries. Only 8 of 24 M3 and 5 of 12 mix66 decision cells were reachable. Neither reached stop 48. The 10 SCuM file labels and six L-PoPI entries have no early stopping when evaluated separately. [Additional combinations](../../results/radius48/windows.csv) reuse observed pairs. Overlapping conditions do not increase the independent device count. These results cannot guarantee 95% coverage on a new manufacturing population.

The table reader and live calculator require only the Python standard library. Pilot scores 2, 3 and 5 are illustrative.

```sh
python3 src/radius48.py --view decomposition --source legacy51 --group paid --stop all
python3 src/radius48.py --view diagnosis --repeat 1
python3 src/radius48.py --panel fresh --method radius48 --group stops --stop all
python3 src/radius48.py --panel new_windows --method radius48 --group paid --stop all
python3 src/radius48.py --view savings --method radius48 --phase raw
python3 src/radius48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19
python3 src/radius48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19 --pilot 2 3 5
```

Follow the [existing input format](flex48.md). Add a list of pair percentages, `pairs_pct`, to each row of the second schedule. Replace `--schedule` and `--pilot` with `--input measured.json` and keep the same settings. Full regeneration requires the previous report's inputs and dependencies, including Python 3.12 and NumPy 1.26.4. This run added `--cache` to both batch commands using locally prepared pair matrices verified by hash. With the original files prepared, run the following commands.

```sh
shasum -a 256 -c validation/radius48.sha256
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/radius48_batch.py --workers 5
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/radius48_precision.py --workers 5
python3 -m unittest discover -s tests -p test_radius48.py
```
