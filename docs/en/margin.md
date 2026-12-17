# Testing stopping-sample correction on XMC and TalTech

[Experiment reports](README.md) · [Korean edition](../ko/margin.md)

**Mean RMSE and target exceedance rate fell for both XMC and TalTech on two new assignments.** Results went in the same direction across the 300 conditions excluding bimodality and the 328 including it. STM32 stayed unchanged. XMC improved most, and TalTech gains concentrated in RF. With the fixed XMC2015 parameters used by default for individual estimates, all 1,412 evaluated rows matched the previous results.

[Commit freezing rules and plan](https://github.com/Kowntaewook/sram-puf-cli/commit/79a1188a19cdfff90028d57358fe1f62c6664ca2) · [Previous experiment](shape.md) · [Summary](../../results/margin/summary.csv) · [Condition comparisons](../../results/margin/conditions.csv) · [Correction effects](../../results/margin/events.csv)

## 1. Why did only STM32 improve previously?

We reproduced the previous 300 synthetic conditions excluding bimodality (`dev`, seed 20270204). Previous `shape` correction could change estimates only after a 24-board stop when `route` proposed one of three actions.

| Family | All trials | 24-board stops | Previous candidates for three actions | Actual additional corrections |
|---|---:|---:|---:|---:|
| XMC | 640,000 | 342,205 | 0 | 0 |
| STM32 | 560,000 | 308,583 | `tail` 5,500 | `few_low` 680, `many_low` 1,248 |
| TalTech | 4,800,000 | 4,776,067 | 0 | 0 |

- **XMC.** The `upper` path used a trimmed mean for large upper scores in 497,552 trials. This substantially lowers the original mean and adds a training-derived value above the trimmed mean. Upper excess was 0.09376 percentage points (pp) when trained without XMC and 0.31039 pp with fixed XMC2015 parameters. Underestimation remained when scores including the first round were high and little was restored. Many trials stopped at 36 or 48 boards.
- **TalTech.** In 4,750,814 trials stopping at 24 boards the initial `shape` or `weak` rule passed unchanged through the final stage. This initial `shape` rule shares its name with the entire previous method. Some RF samples had high values pulling up the mean, but correction insufficiently accounted for the gap between mean and trimmed mean.
- **STM32.** All 5,500 candidates followed the `tail` path rechecking the tails. Eligibility for the three actions directly explains the concentration of previous gains in STM32. These counts describe software decisions. The data cannot establish physical causes of distribution changes in devices.

### Why did exceedances rise for bimodal XMC2016?

At target 0.5 pp with at least three scores in the top 25% of the range, `upper_support` restored first-round rank correction, raising the estimate by one quarter of the standard error (SE). Ten of 67 restorations newly crossed target in development. In all ten, estimates already lay on the high side and mean error rose from **+0.44508 to +0.56602 pp**.

In all ten cases the unbiased sample variance of the eight scores including the first round was smaller than that of the other 16. In the separate `s1.75_tanh4` distribution at the same target, all 13 development cases benefiting from restoration had greater first-group variance. Upper counts alone poorly distinguish these situations.

## 2. Changes

The [decision function](../../src/margin_adjustment.py) uses three mutually exclusive actions. Earlier assignments supported comparisons of trimming, standard error, round ranks and sample dispersion. Uniformly reducing all upper or all central corrections increased errors in some families. The following thresholds are empirical choices from development.

1. **Withhold restoration based on variance** (`variance_hold`). When `upper_support` is proposed at 24 boards and first-group variance is lower, keep the existing `route` correction. Compute variances with 7 and 15 degrees of freedom respectively.
2. **Limit excessive downward correction** (`upper_limit`). Apply to `upper` when lowering the mean at 24, 36 or 48 boards. Require first-round scores to exceed the other scores in at least 75% of pairs, counting ties as half, and the amount added above the trimmed mean to be below SE/2. Use the smaller of the sample mean and trimmed mean + SE/2.
3. **Reduce only large upper deviations** (`trim_excess`). At 24 boards require initial `shape` or `weak` with no final change, sample SD below training IQR and rank probability below 75%. When SE is at least 75% of target, subtract half the positive part of sample mean − trimmed mean − SE from the previous estimate.

Trim one sixth from each end. Repeat the last check per target even on a shared sample. Use only nine-read assignments, scores through stopping, training parameters and target. Exclude family name, transformation name, full scoring mean, seed and subsequent scores from decisions. Preserve stopping, range checks and the 101-read reference.

## 3. Did the effects hold on new assignments?

Following the [earlier split](compact.md), hold out one of XMC, STM32 and TalTech and reestimate four parameters from the other two. Exclude XMC2015 from holdouts. The primary assignment (`fresh`) used 20270212 and confirmation (`confirm`) used 20270213 with 20,000 trials per condition. All methods shared assignments and stopping samples.

### 300 excluding bimodality

Entries show previous `shape` → new `margin`. Weight conditions equally within families and family means equally overall. Average condition RMSEs. The exceedance rate is the fraction of absolute errors strictly above each target.

| Assignment | Family | Mean RMSE (pp) | Mean exceedance rate (%) |
|---|---|---:|---:|
| Primary | XMC 32 | 0.27280012 → 0.24628606 | 30.003281 → 23.737656 |
| Primary | STM32 28 | 0.22271061 → 0.22271061 | 13.553571 → 13.553571 |
| Primary | TalTech 240 | 0.07644740 → 0.07642998 | 0.668208 → 0.664562 |
| Confirmation | XMC 32 | 0.27333781 → 0.24701735 | 30.166094 → 23.905469 |
| Confirmation | STM32 28 | 0.22310587 → 0.22310587 | 13.731607 → 13.731607 |
| Confirmation | TalTech 240 | 0.07634926 → 0.07633217 | 0.659438 → 0.655687 |

In the primary assignment XMC net reductions in exceedances were 3,036 at 24 boards, 1,596 at 36 and **35,468 at 48**. Effects were largest at the maximum sample size. For TalTech, correction changed at 8,662 stops at 24 boards, reducing mean signed error from +0.08164 to +0.06933 pp. There were 189 resolved and 14 new exceedances. These are unweighted totals.

### 328 including bimodality

| Assignment | Family | Mean RMSE (pp) | Mean exceedance rate (%) |
|---|---|---:|---:|
| Primary | XMC 36 | 0.28303096 → 0.25577509 | 31.350972 → 25.055139 |
| Primary | STM32 32 | 0.21688881 → 0.21688881 | 13.088437 → 13.088437 |
| Primary | TalTech 260 | 0.07494102 → 0.07492494 | 0.629942 → 0.626577 |
| Primary | Family mean | **0.19162026 → 0.18252961** | **15.023117 → 12.923384** |
| Confirmation | XMC 36 | 0.28345765 → 0.25636666 | 31.475972 → 25.174306 |
| Confirmation | STM32 32 | 0.21749232 → 0.21749232 | 13.262969 → 13.262969 |
| Confirmation | TalTech 260 | 0.07483935 → 0.07482357 | 0.620885 → 0.617423 |
| Confirmation | Family mean | **0.19192977 → 0.18289418** | **15.119942 → 13.018232** |

- On the primary assignment XMC changes were −0.027256 ± 0.000225 pp in RMSE and −6.295833 ± 0.055815 pp in rate. TalTech changes were −0.00001608 ± 0.00000053 pp and −0.003365 ± 0.000319 pp respectively. The ± terms are Monte Carlo standard errors from a 20-block jackknife grouping common trial indices. They exclude uncertainty across chip types and training families.
- Among 328 conditions the primary assignment gave 68 RMSE gains and two losses, 50 rate gains and four losses. Confirmation gave 69/2 and 58/4 respectively. Remaining differences were ties within 10⁻¹².
- Primary three-family means were RMSE 0.20227791 pp and rate 14.912900% for no correction, 0.19168556 pp and 15.027288% for six-rule `full`, and 0.19165761 pp and 15.026728% for `route`. The 328 include the 300, so their counts cannot be summed.

### Which action helped under bimodality?

For XMC2016 at 0.5 pp, the first two numeric columns show `shape` → `margin`. The last two show net exceedances saved by mutually exclusive actions.

| Assignment | RMSE (pp) | Rate (%) | Variance hold | Downward limit |
|---|---:|---:|---:|---:|
| Development 20,000 | 0.394097 → 0.347400 | 21.825 → 14.835 | 10 | 1,388 |
| Earlier post hoc 100,000 | 0.393468 → 0.347015 | 21.879 → 15.316 | 42 | 6,521 |
| Primary 20,000 | 0.395524 → 0.348913 | 22.095 → 15.440 | 3 | 1,328 |
| Confirmation 20,000 | 0.395190 → 0.348603 | 22.005 → 15.345 | 6 | 1,326 |

In the primary assignment the variance check withheld 60 of 64 restorations and prevented all three new exceedances caused by restoration. In confirmation it withheld 49 of 55 and prevented six of seven. **Most of the rate reduction came from limiting downward correction.** One of 43 restoration-induced exceedances also remained in the prior 100,000 trials.

`no_restore` cancels every `upper_support` action in the previous method. Its primary rate was 22.080%. For `s1.75_tanh4` at 0.5 pp, canceling all increased RMSE from 0.452511 to 0.452632 pp. The variance check retained all ten restorations there. Adding the downward limit yielded 0.441580 pp.

### Where did performance deteriorate?

- **TalTech.** Both means fell in all four RF panels on the primary assignment. The SRAM rate was unchanged and the RMSE change smaller than the reassignment standard error. Both assignments worsened RMSE and rate for RF m4_a and m4_b at doubled SD (`sd_2`), target 0.2 pp. For 306 changed m4_a and 683 changed m4_b trials, primary mean errors were already −0.03774 and −0.02539 pp. Extra downward correction took them to −0.04529 and −0.03486 pp, adding three and four net exceedances respectively.
- **XMC.** RMSE fell in all 36 conditions, but at target 0.5 pp, 0.5× and 0.75× SD each added one primary exceedance. Confirmation at 0.5× SD added two and one at 0.5 and 0.4 pp respectively.
- **Other transformations.** Across 28 original, 156 asymmetric and 56 power conditions both means fell for XMC and TalTech and stayed unchanged for STM32. Only XMC improved in the 28 atan conditions. Among 144 additional distributions the three-family means fell by 0.006853 pp in RMSE and 0.348444 pp in rate. TalTech `s1.75_tanh2` and `s1.75_tanh4` had eight higher RMSEs and four higher rates.

### Earlier gains and defaults

Among 18 previous development cases, losses did not recur for the nine STM32 conditions against `compact` or the nine additional distributions against `full`. Under fixed XMC2015 parameters, the historical 340 retained one RMSE loss and zero rate losses against `transfer`. The fixed eight P6 conditions retained zero losses. Counts of five and six among the 328 synthetic conditions at 20270128 also stayed unchanged.

**None of the new actions fired in any condition checked with XMC2015 parameters.** Even at the lowest target of 0.2 pp, `trim_excess` requires sample SD of at least 0.15 × √24 ≈ 0.735 pp. It must also fall below the training IQR, which is only 0.572 pp for XMC2015. These criteria cannot both hold. The TalTech holdout training IQR is 1.366 pp. Holdout gains cannot be attributed to the fixed-parameter method.

These results reassign existing data and synthetic transformations. Agreement in direction across evaluations still leaves independent validation on new families open. Variation in gains across families and losses in some conditions motivated keeping existing defaults.

## Running and reproducing the study

Run from the repository root. The default shows the 300 primary conditions excluding bimodality. Use `--sample confirm` for the second assignment and `--format json` or `--format csv` for alternative formats.

```sh
python3 src/margin.py
python3 src/margin.py --subset changed
python3 src/margin.py --sample confirm --subset changed
python3 src/margin.py --subset changed --group RF_128x64_m4_a
python3 src/margin.py --sample dev --view conditions --subset other300
python3 src/margin.py --sample dev --view events --subset xmc05
python3 src/margin.py --sample repeat --view events --subset xmc05
python3 src/margin.py --subset xmc_tanh --against no_restore
python3 src/margin.py --sample focus --subset stm9 --against compact
python3 src/margin.py --sample focus --subset extra9 --against full
python3 src/margin.py --sample replay --subset main340 --against transfer
python3 src/margin.py --sample prior --subset p6 --against transfer
python3 src/margin.py --lane fixed --subset changed
```

- In the [condition table](../../results/margin/conditions.csv), `rounds_keep`, `weak_center` and `tail` count previous path candidates. `upper` and `central` count initial decisions. `variance_hold`, `upper_limit` and `trim_excess` count new actions.
- In the [branch table](../../results/margin/events.csv), `created` and `saved` count new and resolved exceedances from `shape` → `margin`. `restore_*` covers restoration changes from `route` → `shape`. `restore_kept` counts restorations retained under the new method. `mse_delta_pp2` divides summed branch squared-error differences by all trials in the condition. Summing contributions within a condition recovers the MSE difference.

### Actual assignments and individual scores

Provide 24, 36 or 48 percentage scores in balanced order with `--scores` and actual assignment order via `--order`. Use `--train` to choose [previously trained parameters](../../results/compact/splits.csv). To match the experiments use `STM32+TalTech` for XMC holdout, `XMC+TalTech` for STM32 holdout and `XMC+STM32` for TalTech holdout. Omitting it uses XMC2015. The synthetic example's first command stops at 24 boards and changes the estimate from 3.98496787 to 4.03834304%.

```sh
python3 src/margin.py --scores examples/margin_scores.json --order 1 2 3 4 5 6 7 8 9 --target-rmse 0.5 --train STM32+TalTech
python3 src/margin.py --scores examples/margin_scores.json --order 1 2 3 4 5 6 7 8 9 --target-rmse 0.5
```

### Full recomputation

Tested with the Python 3.12 standard library. The number in the first command sets parallel workers. This rewrites the result tables.

```sh
python3 src/margin_study.py 4
python3 -m unittest discover -s tests
```

The [validation specification](../../results/margin/spec.json) lists input hashes and trial counts by seed. There are 1,438 replayed and 1,424 newly assigned rows, totaling 2,862 rows and 58.52 million trials. Samples recur across conditions and evaluation methods, so these counts do not represent independent samples.
