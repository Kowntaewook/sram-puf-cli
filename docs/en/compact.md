# Chip-family holdout and simpler correction rules

[Experiment reports](README.md) · [Korean edition](../ko/compact.md)

**We retain all six rules.** Combinations chosen on training families slightly increased mean RMSE in each held-out family. With the existing XMC2015 parameters, five rules omitting `weak` preserved both means. Some conditions lost earlier gains, so we provide the simplified variant through a separate experimental CLI.

[Frozen selection code and plan](https://github.com/Kowntaewook/sram-puf-cli/commit/34109630109f17474a83503287aa03336de7e32c) · [Splits](../../results/compact/splits.csv) · [Retention of earlier gains](../../results/compact/transfer.csv)

## Did combinations that worked in training transfer across families?

Each change is relative to **all six rules with the same parameters** in that family. Positive values indicate deterioration. Training equally weights the remaining two families. The ± term is one Monte Carlo standard error from reassignment. Differences use percentage points (pp).

| Held out | Rules removed in training | Training RMSE Δ (pp) | Training exceedance Δ (pp) | Evaluation RMSE Δ (pp) | Evaluation exceedance Δ (pp) |
|---|---|---:|---:|---:|---:|
| XMC | rounds, trim, spread, weak | −0.00005159 | −0.004233 | +0.00000024 ± 0.00000248 | −0.000556 ± 0.000686 |
| STM32 | tail, weak | −0.00000981 | −0.000490 | +0.00000306 ± 0.00000135 | +0.001406 ± 0.000698 |
| TalTech | trim, spread | −0.00002287 | −0.000750 | +0.00000104 ± 0.00000013 | +0.000077 ± 0.000035 |

**0/3** families met the prespecified criterion of maintaining both metrics. With equal family weights, mean RMSE went from 0.19085887 to 0.19086032 pp and exceedance rate from 14.911466% to 14.911775%. The XMC RMSE increase was smaller than its standard error. Training gains did not carry over intact, but the results cannot establish overfitting in all three families.

- **XMC.** `rounds` fired only 65 times in training and 923 times in primary evaluation. In eight separate bimodal conditions, removing this rule alone raised mean RMSE by 0.000679 pp and the rate by 0.11125 pp.
- **STM32.** `weak` never fired. Removing `tail` created 13 exceedances and resolved four, a net increase of nine.
- **TalTech.** Removing either `trim` or `spread` alone worsened both metrics. Retained because it never fired in training, `weak` fired 28,024 times in evaluation. Removing it alone saved 13 exceedances. We kept the selected combination after seeing these results.

### Single-rule ablations

The 328 synthetic holdout conditions provide total activations and exceedance counts across trials. Mean differences weight the three families equally.

| Removed | Activations | Mean RMSE Δ (pp) | Mean rate Δ (pp) | New / resolved |
|---|---:|---:|---:|---:|
| rounds | 1,170 | +0.00000064 | −0.000185 | 19 / 23 |
| trim | 453 | +0.00000050 | +0.000117 | 4 / 0 |
| spread | 45,827 | +0.00000595 | +0.000742 | 58 / 42 |
| tail | 5,420 | +0.00000102 | +0.000469 | 13 / 4 |
| weak | 28,024 | −0.00001176 | −0.000083 | 0 / 13 |
| dense | 368,674 | +0.00032333 | +0.005943 | 123 / 1 |

All primary effects of removing `weak` came from TalTech. Zero activations in XMC and STM32 leave its utility there uncertain. Automatic selection without protection for inactive rules lowered three-family mean RMSE by 0.00001031 pp and raised the rate by 0.000226 pp.

### Simple estimators

| Estimator at the same stop | Mean RMSE (pp) | Mean exceedance rate |
|---|---:|---:|
| Uncorrected mean | 0.20157189 | 14.826053% |
| Median | 0.30177651 | 33.653079% |
| Mean trimmed by one sixth per side | 0.24099435 | 24.656940% |
| Previous selector | 0.19117881 | 14.918468% |
| All six rules | 0.19085887 | 14.911466% |
| Automatic family-specific simplification | 0.19086032 | 14.911775% |

The uncorrected mean had a lower rate than all six rules, especially for XMC (28.9825% versus 31.2286%). Parameter choice also mattered. For XMC with all six rules, mean RMSE was 0.164487 pp with existing XMC2015 parameters and 0.282504 pp with parameters from the other families. Possible board overlap with XMC2015 precludes interpreting the former advantage as independent validation.

## How far can the existing CLI be simplified?

Of 64 training combinations, only **all six rules and five excluding `weak`** preserved both means in every family. The [five-rule implementation](../../src/compact_adjustment.py) omits fallback when evidence of concentration at both extremes is weak, retaining the previous `selector` correction.

| New evaluation with fixed parameters | Mean RMSE, full → five (pp) | Mean rate, full → five | RMSE gains / losses | Rate gains / losses |
|---|---:|---:|---:|---:|
| 328 synthetic | 0.15121899 → 0.15121538 | 7.141168% → 7.141155% | 56 / 12 | 1 / 0 |
| 28 original | 0.149408856 → 0.149408855 | 6.817000% → 6.817000% | 4 / 0 | 0 / 0 |
| 156 asymmetric | 0.163161820 → 0.163161822 | 8.196208% → 8.196208% | 0 / 4 | 0 / 0 |
| 144 additional distributions | 0.23106745 → 0.23106158 | 18.203646% → 18.203590% | 36 / 0 | 4 / 0 |

In 6.56 million primary trials `weak` fired 2,200 times. Only bimodal RF m2_a at 0.2 pp reduced exceedances, from 143 to 141. The 0.00001282 pp mean rate improvement was comparable to the 0.00000882 pp reassignment standard error.

| Against transfer | RMSE losses, full → five | Rate losses, full → five |
|---|---:|---:|
| Historical 340 synthetic | 1 → 6 | 0 → 0 |
| New 328 synthetic | 5 → 13 | 5 → 5 |

The eight additional RMSE losses came from all four targets each for P6 `light` and `lower`. Each condition activated `weak` once, and its removal increased RMSE by at most 0.00000034 pp. Sharing assignments across targets prevents counting eight independent failures.

Individual inputs require nine-read assignments. With the same 24 scores in the [synthetic example](../../examples/compact_scores.json), all six rules estimate 5.2812500% and five rules 5.2799020%.

```sh
python3 src/refine.py --scores examples/compact_scores.json --reference 9 --order 1 2 3 4 5 6 7 8 9
python3 src/compact.py --scores examples/compact_scores.json --order 1 2 3 4 5 6 7 8 9
python3 src/compact.py --view transfer --group all
```

## What did we separate?

The [existing final correction](refine.md) adjusts the selected correction once more after measurement. This requires nine-read assignments, stopping at 24 boards and disagreement between candidates. We simplify only the six final actions. Earlier corrections, measurement order, stopping conditions and safety checks remain fixed. Fewer rules save no reads or devices.

- **Family holdout** accounts for board overlap across [XMC years](correction.md) and chip sharing among [five TalTech configurations](taltech.md). Hold out XMC, STM32 and TalTech in turn, excluding all transformations, targets and reassignments from the same devices together. P6 and four RF configurations share a hardware sample.
- Each fold omits XMC2015. Compute IQR, RMS deviations from the median in each tail and upper-sixth excess using only original nine-read panels in the two remaining families. Average parameters within families and then across the two families. Use the same parameters throughout estimation. Reserve full panel means for retrospective scoring.
- **Existing CLI comparison** fixes XMC2015 parameters. Choose one combination on 328 existing synthetic conditions across all families and evaluate with fresh draws. This assesses robustness to resampling the same chips.
- Results from all three families informed previous formulas and thresholds. Validation covers only parameter estimation and rule selection after [freezing the criteria](validation/COMPACT_PLAN.md). Performance on new manufacturers or lots remains unknown.

## How rules were removed

| Action | Effect when triggered |
|---|---|
| `rounds` | Raise the estimate by one quarter of a standard error when the first-round group ranks high. |
| `trim` | Incorporate the trimmed mean and standard error after recomputing the center. |
| `spread` | Incorporate the trimmed mean and standard error after dispersion adjustment. |
| `tail` | Revert to the earlier correction with strong tail influence and weak round-rank evidence. |
| `weak` | Revert to the earlier correction with weak concentration at the extremes and a narrow center. |
| `dense` | Move 20% toward the midrange with clear concentration at both ends. |

At most one final action fires per trial. Disabling it restores the `selector` correction on that trial. Disabling `rounds` cannot trigger `spread` instead. Recheck `near` per target even at the same stopping point. Retain observed-range checks.

Reconstruct all 64 combinations by adding **squared-error and exceedance-count differences** between `selector` and the full method only for disabled actions. Take square roots after aggregation. Check every condition for agreement with `selector` when all six actions are off.

Selection uses existing synthetic conditions within training families only. Retain the fewest rules that increase neither mean metric in any training family, with numerical tolerance 10⁻¹². Break ties by worst-family RMSE difference then worst-family rate difference. Retain rules inactive throughout training. Report results without this protection as `unprotected`.

## Evaluation units and files

- Primary nine-read evaluation covers 36 XMC, 32 STM32 and 260 TalTech synthetic conditions. Report 28 originals, 156 asymmetric and 144 additional distributions including bimodality separately. `macro` weights conditions equally within families then families equally. For historical comparisons `main340` includes 12 synthetic 101-read conditions and averages by condition alone.
- Pair methods on identical 20,000 assignments per condition. Originals and primary synthetic conditions use 20270128, asymmetry 20270129 and additional distributions 20270130. Compute mean, median and one-sixth-per-side trimmed mean at matching stops.
- Count only absolute error **strictly above** targets of 0.2, 0.3, 0.4 and 0.5 pp. Mean differences subtract six-rule results with identical parameters from candidate results. Negative indicates improvement. Jackknife standard errors omitting common indices across 20 blocks reflect reassignment variation alone. Repetitions and conditions add no independent chips.
- [Splits and parameters](../../results/compact/splits.csv) · [64 training combinations](../../results/compact/grid.csv) · [Single-ablation training and evaluation gaps](../../results/compact/gaps.csv) · [Method summaries and standard errors](../../results/compact/summary.csv) · [New and resolved cases by ablation](../../results/compact/ablations.csv) · [Panels](../../results/compact/panels.csv) · [Conditions](../../results/compact/conditions.csv) · [Run specification](../../results/compact/spec.json)

## Reproduction

Run from the repository root. The first commands read saved tables. The last recomputes every table using only the standard library and four worker processes.

```sh
python3 src/compact.py
python3 src/compact.py --view gaps --group XMC
python3 src/compact.py --view summary --group macro
python3 src/compact.py --view ablations --lane fixed --group TalTech
python3 src/compact.py --view panels --subset original
python3 src/compact.py --view conditions --lane replay --group STM32 --format csv
python3 src/compact.py --view grid --group fixed --format json
python3 src/compact_study.py 4
```
