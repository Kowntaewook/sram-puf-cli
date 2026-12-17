# Correcting the stopping sample after losses on STM32 and additional distributions

[Experiment reports](README.md) · [Korean edition](../ko/shape.md)

**Mean RMSE and target exceedance rate both fell slightly across 300 conditions excluding the bimodal transformation.** All gains came from STM32. XMC and TalTech were unchanged on both metrics. Bimodal XMC had more exceedances than the previous method, so we kept the existing CLI default.

[Rules and plan frozen before validation](https://github.com/Kowntaewook/sram-puf-cli/commit/b281acd154b28889fef065251cd3c80f9b6c9a73) · [Previous experiment](route.md) · [Causes by condition](../../results/shape/causes.csv) · [Family results](../../results/shape/summary.csv)

## What happened to the original 18 losses?

The previous experiment's fresh assignments became development data (`dev`). STM32 uses the [simplified `compact` method](compact.md) as comparator and additional distributions use [all six rules, `full`](refine.md). Entries show **counts of conditions worse than each comparator** for previous `route` → new `shape`. Panel, transformation and target stayed fixed while assignments changed.

| Fixed list | Development | New, 20,000 per condition | Post hoc, 100,000 per condition |
|---|---:|---:|---:|
| 7 STM32 RMSE | 7 → 0 | 5 → 3 | 7 → 0 |
| 4 STM32 rate | 4 → 0 | 0 → 1 | 2 → 0 |
| 9 additional-distribution RMSE | 9 → 0 | 5 → 1 | 5 → 1 |

Two STM32 conditions overlapped across lists, giving 18 distinct conditions. All resolved in development. On new assignments some no longer reproduced even with the previous method. The new method lost on the designated metric in **four distinct conditions**.

- STM32 RMSE exceeded the comparator by 0.00000469 percentage points (pp) for `two_modes` at 0.3 pp and by 0.00001164 and 0.00001468 pp for `chip_light` at 0.5 and 0.4 pp respectively. The last condition also had two more exceedances.
- For XMC2016 `s1.75_tanh4` at 0.5 pp the RMSE deficit fell from 0.00020452 to 0.00003230 pp. Additional repetitions retained a 0.00000886 pp deficit.
- Across **all 32 new STM32 conditions**, including those outside the lists, RMSE losses against `compact` fell from eight to four (five resolved, one new). Rate losses rose from zero to one.

[Fixed 18 comparisons](../../results/shape/focus.csv) · [All loss transitions](../../results/shape/losses.csv) · [Additional trials by condition](../../results/shape/repeat_conditions.csv)

## Why did losses arise?

We tracked only **trials with changed correction** on matching board assignments and stopping scores. The following differences occurred in development.

| Condition | Action and effect |
|---|---|
| 7 STM32 RMSE losses | `light` and `chip_light` each at 0.3, 0.4 and 0.5 pp, plus `two_modes` at 0.3 pp. The previous method retained the six-rule `tail`, which simplification omitted. Only two changed trials determined the bimodal comparison. |
| 4 STM32 rate losses | One extra case each for `light` and `chip_light` at 0.4 pp, and one and two for `sd_0.75` at 0.4 and 0.3 pp. All five were overestimates. At `sd_0.75` RMSE fell but near-boundary cases crossed target. |
| 8 TalTech RF `atan3` conditions | `weak_center` shifted toward the midrange 45 times for m2_b and 56 for m4_b. RMSE rose by 0.00000441 and 0.00000316 pp respectively per target. The same changes repeated across four targets on both panels. |
| 1 XMC2016 `s1.75_tanh4` condition | Omitting first-round rank correction in 17 `rounds_keep` trials added 0.00017435 pp² MSE. One `rounds_center` trial saved 0.00003472 pp². We restored rank correction for 15 of the 17 with at least three scores in the upper band. |

In the [branch table](../../results/shape/causes.csv), `*_minus_base_mse_pp2` divides summed branch squared-error differences by all trials in the condition. Summing within conditions gives the MSE difference. `created` and `saved` are new and resolved exceedances. The correction rules explain observed differences. The data cannot identify physical causes in the chips.

## Changes

Apply the [new rules](../../src/shape_adjustment.py) only at 24-board stops with nine-read assignments. Count scores in the bottom and top 25% of the observed minimum-to-maximum range separately. SE denotes standard error and IQR interquartile range.

1. **Omitted first-round correction** (`rounds_keep`). With at least three upper scores, restore the original rank correction (`upper_support`).
2. **Weak concentration at both ends** (`weak_center`). When midrange exceeds the mean by less than 1.25 SE, cancel the midrange shift (`small_pull`). Return to the `transfer` correction proposed by `weak` in `full`.
3. **Tail correction** (`tail`). Check the following only when first-round rank probability is below 0.7.
   - With at least 15 scores across both outer 10% bands and IQR at least one third of full range, move 20% from `selector` toward the midrange (`wide_core`).
   - When IQR is below one fifth of full range, SE ≥ 0.25 pp, upper count ≥ 3 and lower count ≤ 6, check whether the mean minus the mean trimmed by four scores per side is at most SE/4.
   - If so, lower the estimate by SE/8 (`few_low`) for one lower score, or for two when the median exceeds the mean. Skip this for two when SE is at least 87.5% of target. Raise by SE/4 (`many_low`) for four to six lower scores, or for three when the median is no greater than the mean.

Keep all other behavior, observed-range checks and stopping criteria at 24, 36 and 48 boards. Decisions use assignments, stopping scores and target alone. They exclude family, transformation, true mean and later samples. Thresholds are empirical choices from earlier data.

## Family holdout on new assignments

Reestimate four parameters from two of XMC, STM32 and TalTech and score the third. The [existing split](compact.md) excludes XMC2015 from holdouts. Exceedance means absolute error **strictly above** target. Weight conditions equally within families and families equally overall. Average condition RMSEs and count differences at most 10⁻¹² as ties.

### 300 conditions excluding bimodality

This is the primary comparison in the [validation plan](validation/SHAPE_PLAN.md). Entries show `route` → `shape`. The 300 had identical scores for `route` and `full`.

| Family | Conditions | Mean RMSE (pp) | Mean rate (%) |
|---|---:|---:|---:|
| XMC | 32 | 0.27272100 → 0.27272100 | 30.039219 → 30.039219 |
| STM32 | 28 | 0.22349176 → 0.22339265 | 13.718571 → 13.706250 |
| TalTech | 240 | 0.07669654 → 0.07669654 | 0.677958 → 0.677958 |
| Family mean | 300 | **0.19096977 → 0.19093673** | **14.811916 → 14.807809** |

- Mean differences were −0.00003304 ± 0.00000282 pp in RMSE and −0.004107 ± 0.000735 pp in rate. The ± terms are Monte Carlo standard errors from a 20-block jackknife grouping common trial indices. They exclude uncertainty across chip types.
- RMSE improved in 15 conditions and worsened in three. Rate improved in 11 and worsened in one. Before weighting, 83 exceedances resolved and 14 arose against the previous method.
- Only STM32 `few_low` and `many_low` drove changes. At 1.05× SD and 0.4 pp, RMSE fell by 0.000519 pp and rate by 0.105 pp. At 0.3 pp under the same transform, RMSE rose by 0.00000616 pp.

### Did earlier gains hold?

The 328 include 28 bimodal conditions. Entries show **six-rule `full` → previous `route` → new `shape`**.

| Family | Conditions | Mean RMSE (pp) | Mean rate (%) |
|---|---:|---:|---:|
| XMC | 36 | 0.28289335 → 0.28287834 → 0.28288672 | 31.383472 → 31.381667 → 31.383056 |
| STM32 | 32 | 0.21778867 → 0.21776819 → 0.21765724 | 13.260156 → 13.260156 → 13.249375 |
| TalTech | 260 | 0.07520623 → 0.07515909 → 0.07515443 | 0.637885 → 0.637442 → 0.637442 |
| Family mean | 328 | 0.19196275 → 0.19193520 → 0.19189946 | 15.093838 → 15.093088 → 15.089958 |

- Against `full`, both means fell in all three families. RMSE improved in 38 and worsened in three. Rate improved in 16 and worsened in one. Against `route` the respective counts were 33/8 and 11/2, and **both XMC means rose**.
- Among **28 bimodal conditions**, 23 RMSEs and five rates improved against `full` with no regressions. Against `route` mean RMSE fell from 0.19951660 to 0.19945695 pp but rate rose from 17.441250% to 17.445417%. At XMC2016 target 0.5 pp, 67 `upper_support` actions added ten exceedances. Restoring correction helped on additional distributions but hurt here.
- The **uncorrected mean** on 328 gave RMSE 0.20224859 pp and rate 14.898425%, a lower rate. On 300 excluding bimodality it gave RMSE 0.20237740 pp and rate 15.033373%, both above the new method.
- With the **fixed XMC2015 reference** (`fixed`), losses against `transfer` stayed at one RMSE and zero rate across the historical 340 and zero for the eight P6 cases. Among 328 at 20270128, RMSE losses stayed at five and rate losses rose from five to six. STM32 `sd_1.05` at 0.3 pp added one exceedance. Among 328 new fixed-reference conditions the counts stayed at four and seven.

### Original data and separate transformations

Entries show `route` → `shape` in the new holdout. Power transformations preserve signs, raise absolute standardized scores to powers 0.9 and 1.1 and restore original mean and SD. All seven panels stayed within range.

| Data | Conditions | Mean RMSE (pp) | Mean rate (%) |
|---|---:|---:|---:|
| Original | 28 | 0.20021185 → 0.20010597 | 16.128750 → 16.112917 |
| Asymmetric | 156 | 0.21621820 → 0.21616442 | 20.455736 → 20.449819 |
| Power | 56 | 0.20051862 → 0.20037881 | 16.236833 → 16.216208 |
| Additional distributions | 144 | 0.26223430 → 0.26220595 | 20.784097 → 20.783889 |
| atan | 28 | 0.20731594 → 0.20731551 | 16.458917 → 16.459333 |

Changes on original, asymmetric and power data also came entirely from STM32. For additional distributions RMSE was higher than `route` in 24 and higher than `full` in one. Mean atan rate exceeded the previous method and matched six rules.

### Post hoc repetitions of 100,000 trials

Keeping rules fixed, we selected 32 synthetic STM32 conditions, 24 bimodal conditions from other families, 28 atan and eight additional XMC distributions. We ran 100,000 trials each using seeds 20270209–11. The [additional replay table](../../results/shape/repeat.csv) has overlapping subsets.

- For 28 STM32 conditions excluding bimodality, mean RMSE and rate fell by 0.00010678 and 0.0115 pp respectively against the previous method. Three individual rates rose.
- For 28 bimodal conditions mean RMSE fell by 0.00006398 pp and mean rate rose by 0.003583 pp. Only XMC2016 at 0.5 pp again added exceedances (43). Recurrence in the same direction weakens a purely reassignment-based explanation.

This is **reassignment validation on existing chip data**. Earlier results for these families informed design. Generalization to new families needs independent data. Post hoc repetitions left the primary evaluation and thresholds intact.

## Running and reproducing the study

Run from the repository root to inspect saved results. The default shows 300 new conditions excluding bimodality. Example scores are synthetic.

```sh
python3 src/shape.py
python3 src/shape.py --view focus
python3 src/shape.py --view focus --sample fresh
python3 src/shape.py --view causes --group STM32 --format csv
python3 src/shape.py --view losses --sample dev --subset stm9 --against compact
python3 src/shape.py --view losses --sample fresh --subset extra9 --against full
python3 src/shape.py --view losses --sample replay --subset main340
python3 src/shape.py --subset changed --against full
python3 src/shape.py --subset two_modes --against route
python3 src/shape.py --view repeat
python3 src/shape.py --scores examples/shape_scores.json --order 1 2 3 4 5 6 7 8 9 --target-rmse 0.5
```

`--scores` reads 24, 36 or 48 percentage scores in balanced assignment order. Pass the recorded order of nine actual rounds to `--order`. Individual estimates use fixed XMC2015 parameters. The example stops at 24 and selects `few_low` at 0.5 pp and `tail` at 0.4 pp.

The first two commands below rewrite the [results directory](../../results/shape/) tables. The final number on each sets parallel workers. Tested with the Python 3.12 standard library.

```sh
python3 src/shape_study.py 4
python3 src/shape_followup.py 4
python3 -m unittest discover -s tests
```

- The [validation specification](../../results/shape/spec.json) records file hashes, seeds and condition counts. We reproduced scores and stopping sizes for five earlier methods in 2,396 cases comprising `replay` 372, `prior` 328 × two evaluations and `dev` 684 × two. All 16 at 101 reads matched previous estimates.
- `fresh` used 20,000 trials each for primary synthetic and original at 20270204, asymmetric 20270205, additional 20270206, atan 20270207 and power 20270208. Adding 740 each for holdout and fixed parameters brings [condition scores](../../results/shape/conditions.csv) to 3,876 rows. We counted 78.48 million main and 9.2 million post hoc trials. Reusing assignments across targets and parameter sets prevents interpreting these as independent samples.
- Summary fields `route_created` and `route_saved` always compare previous `route` with the new method regardless of `against`. `passes` indicates whether both means are at most the comparator values. It carries no significance test.
