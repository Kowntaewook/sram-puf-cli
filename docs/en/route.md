# Choosing correction rules from the stopping sample across chip families

[Experiment reports](README.md) · [Korean edition](../ko/route.md)

**On new assignments, mean RMSE fell for all three families. Target exceedance rates fell for XMC and TalTech and stayed unchanged for STM32.** All changes from the six-rule method in the primary 328 came from the bimodal transformation. Some additional distributions had higher RMSE. We retained the existing CLI default.

[Frozen rules and plan](https://github.com/Kowntaewook/sram-puf-cli/commit/fb1bcd64339a479c6a5eedf8efa8751a61ce13f0) · [Previous simplification](compact.md) · [Family comparisons](../../results/route/summary.csv) · [Condition scores](../../results/route/conditions.csv)

## Why did earlier simplification fail?

We recomputed assignment 20270128 for the nine-read reference, holding out XMC, STM32 and TalTech in turn. We estimated parameters from the other two families and tracked only trials changed by earlier simplification. Differences use percentage points (pp).

| Held out | Source | Effect of simplification |
|---|---|---|
| XMC | Omitting first-round rank correction `rounds` 923 times helped at 0.5 pp and hurt at 0.4 and 0.3 pp. | Opposing effects left a 0.00000024 pp mean RMSE increase, below the 0.00000248 pp reassignment standard error. |
| STM32 | `tail` was skipped 5,420 times. The other removed rule, `weak`, never fired. | 13 new and four resolved exceedances. Eight of nine net additions came from 1.05× SD. |
| TalTech | At doubled SD in four RF configurations, 184 `trim` and 26 `spread` actions were omitted. | RMSE rose at 0.4 and 0.5 pp. Omitting each rule added two exceedances. |

In the [branch-level error and exceedance table](../../results/route/causes.csv), `compact_minus_full_mse_pp2` divides the sum of squared-error changes for that branch by **all trials in the condition**. Summing branches within a condition recovers the MSE difference from simplification.

### Eight new P6 losses

Separate from holdout, the `fixed` comparison kept XMC2015 parameters. Five rules raised the number of RMSE losses against `transfer` from five to 13. The additional eight came from two assignments repeated at targets 0.2, 0.3, 0.4 and 0.5 pp. Only one correction per 20,000 trials changed in each condition.

| Transformation | Assignment (zero-based) | Scores in outer 10% bands | Six-rule error (pp) | Five-rule error (pp) | Selection error (pp) |
|---|---:|---:|---:|---:|---:|
| light | 12,963 | 10/24 | +0.036136 | +0.040200 | +0.036136 |
| lower | 19,764 | 6/24 | −0.018726 | −0.031362 | −0.018726 |

Errors are estimates minus the full panel scoring mean. In both cases the span from ordered scores 3 to 22 approached the full range, yet fewer than half the scores clustered at the extremes. Always omitting `weak` increased overestimation in the first and underestimation in the second. The new selection retained `weak` in both assignments. See [changes in all eight conditions](../../results/route/events.csv).

## Selection method

Keep the same measurement order and stopping checks at 24, 36 and 48 boards. At 24-board stops with nine-read assignments, compute the six-rule candidate first. Apply only the extra checks below. As in `dense`, midrange correction moves 20% from the previous selection toward the midpoint of the minimum and maximum.

1. **Concentration at both extremes.** With at least 15 scores across the bottom and top 10% of the observed range, replace `weak` with midrange correction. For `tail` also require IQR at least half the full range.
2. **First-round rank.** For `rounds` count scores in the bottom quarter only when standard error is at least 0.4 pp. Use midrange correction at 16 or more. At 12 or fewer with first-round rank probability below 0.9 use the previous `selector` correction.
3. **Other cases.** Keep existing rules. Recheck target-specific margins for `trim` and `spread` even on identical stopping samples. Fall back to the previous selection outside the observed range.

The [selection function](../../src/route_adjustment.py) receives no chip name, transformation, seed, scoring mean or post-stop scores. This empirical choice uses sample shape without estimating the number of modes in the underlying distribution.

## New random assignments

### Family holdout

Each of 328 synthetic conditions used 20,000 matched assignments and stopping samples. Entries show **six rules → previous simplification → automatic selection**. We weight families equally and conditions equally within families.

| Family | Conditions | RMSE (pp) | Target exceedance rate (%) |
|---|---:|---:|---:|
| XMC | 36 | 0.28318184 → 0.28318607 → 0.28316694 | 31.464306 → 31.465694 → 31.462639 |
| STM32 | 32 | 0.21626743 → 0.21626923 → 0.21624512 | 12.992969 → 12.993125 → 12.992969 |
| TalTech | 260 | 0.07520136 → 0.07520215 → 0.07515583 | 0.641250 → 0.641269 → 0.640942 |
| Family mean | 328 | **0.19155021 → 0.19155248 → 0.19152263** | **15.032841 → 15.033363 → 15.032183** |

- Against six rules, RMSE improved in 23 with 305 ties and exceedance rate improved in six with 322 ties. Mean differences were −0.00002758 ± 0.00000214 pp and −0.000658 ± 0.000144 pp respectively. Individual trials had one new and 29 resolved exceedances.
- Against previous simplification, RMSE improved in 48 and worsened in seven. Rate improved in 13 and worsened in four. All regressions on either metric involved STM32. Both family means fell in all three families.
- Every change against six rules came from `two_modes`. The uncorrected mean gave RMSE 0.20129310 pp and rate 14.786093%. Its rate was lower than automatic selection's.

### Other distributions

We compared against six rules under holdout. The separate `atan` transformation applies `arctan(3z)` to standardized score z and restores the original mean and SD, replacing the previous hyperbolic tangent.

| Data | Mean RMSE (pp) | Mean rate (%) | RMSE gains / losses | Rate gains / losses |
|---|---:|---:|---:|---:|
| 28 original | 0.19965449 → 0.19965449 | 16.044667 → 16.044667 | 0 / 0 | 0 / 0 |
| 156 asymmetric | 0.21631071 → 0.21631071 | 20.476653 → 20.476653 | 0 / 0 | 0 / 0 |
| 144 additional distributions | 0.26397292 → 0.26378451 | 20.871694 → 20.854944 | 84 / 1 | 41 / 0 |
| 28 atan | 0.20704148 → 0.20703857 | 16.446833 → 16.446417 | 13 / 8 | 1 / 0 |

For XMC `s1.75_tanh4` at 0.5 pp in additional distributions, RMSE rose by 0.00015337 pp. With `atan`, RMSE rose by 0.00000441 and 0.00000316 pp for RF m2_b and m4_b respectively across their four targets each. We kept thresholds unchanged.

### Tracking the eight losses under XMC2015 parameters

Counts show conditions worse than `transfer` with the existing CLI parameters, in order of six rules → five rules → automatic selection.

| Replay with existing parameters | RMSE losses | Rate losses |
|---|---:|---:|
| Historical 340 synthetic | 1 → 6 → **1** | 0 → 0 → **0** |
| 20270128 328 synthetic | 5 → 13 → **5** | 5 → 5 → **5** |
| 20270131 328 synthetic | 12 → 12 → **12** | 6 → 6 → **6** |

All eight losses introduced in the previous assignment resolved. On the new assignment even five rules had no losses against `transfer` on the same eight. Against five rules directly, automatic selection had higher RMSE in four and tied in four. The mean difference was +0.000000034 pp. The eight historical resolutions cannot count as eight independent improvements.

Across all 328 new conditions, six rules → automatic selection lowered mean RMSE from 0.15157727 to 0.15156369 pp and rate from 7.171411% to 7.171360%. Compared with five rules, 16 conditions had higher RMSE and none had higher rates.

## Validation scope and reproduction

- `holdout` excludes XMC2015 and recomputes IQR, both tail deviations and upper excess from original panels outside the held-out family. P6 and four RF configurations share 50 chips and form one family. Recompute `full` and `transfer` with matching parameters. `compact` uses combinations previously chosen on the training families. `fixed` compares with the existing XMC2015 CLI and uses five rules for `compact`.
- `replay` covers the existing 372, `prior` the synthetic 328 at 20270128 and `fresh` synthetic and original, asymmetric, additional and atan data at 20270131, 20270201, 20270202 and 20270203 respectively. The 48.88 million condition trials include comparisons using shared assignments under both parameter sets. All 16 outputs with 101 reads were unchanged.
- Count only absolute error above target. Numerical tolerance is 10⁻¹². The ± terms are 20-block jackknife standard errors omitting common trial indices together. They reflect only reassignment variation. Earlier results from all three families informed rule development. New draws and transformations reuse devices. Independent validation on new families or manufacturing lots remains open.

[Protocol](validation/ROUTE_PLAN.md) · [Run specification](../../results/route/spec.json) · [Selection branches](../../results/route/branches.csv) · [Losses against previous correction](../../results/route/transfer.csv)

Run from the repository root. For individual scores supply actual round numbers assigned to design positions. The last command rebuilds all evaluation tables with four worker processes.

```sh
python3 src/route.py
python3 src/route.py --against compact
python3 src/route.py --view events
python3 src/route.py --view transfer --sample prior --lane fixed
python3 src/route.py --view causes --group STM32 --format csv
python3 src/route.py --view branches --subset peaks --format json
python3 src/route.py --view conditions --subset atan --format csv
python3 src/route.py --scores examples/compact_scores.json --order 1 2 3 4 5 6 7 8 9
python3 src/route_study.py 4
```
