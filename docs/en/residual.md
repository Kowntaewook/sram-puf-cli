# Residual error by stopping count

[Experiment reports](README.md) · [Korean edition](../ko/residual.md)

[Plan](validation/RESIDUAL_PLAN.md) · [Rule lock](https://github.com/Kowntaewook/sram-puf-cli/commit/a3952184ecc2c7c6c9f134edafc5e4cec00d8e73) · [Additional check](validation/RESIDUAL_CHECK.md) · [Summary](../../results/residual/summary.csv) · [Per cell](../../results/residual/conditions.csv) · [By stop](../../results/residual/events.csv)

Holding board assignments and stopping decisions fixed lets us compare corrections using only information available at 24, 36 or 48 boards. The three-rule variant gives the largest average improvement under a fixed XMC2015 reference. Omitting the stronger first-position correction preserves earlier loss counts and avoids a small STM32 regression at the price of a smaller gain. Existing CLI defaults remain unchanged.

## Diagnosing the remaining losses

In the [prior comparison](margin.md), `margin` lost to `shape` in two RMSE cells and four exceedance cells in each of two family holdouts. Two RF cases lost on both metrics. XMC losses differed by assignment. Their union contains five cells.

| Group and transformation | Target (pp) | Net additional exceedances, development 1 | Net additional exceedances, development 2 |
|---|---:|---:|---:|
| RF m4_a, SD × 2 | 0.2 | 3 | 3 |
| RF m4_b, SD × 2 | 0.2 | 4 | 6 |
| XMC2016, SD × 0.5 | 0.5 | 1 | 2 |
| XMC2016, SD × 0.5 | 0.4 | 0 | 1 |
| XMC2016, SD × 0.75 | 0.5 | 1 | 0 |

In the first development assignment, `trim_excess` affected 306 m4_a and 683 m4_b paths ending at 24. Mean errors were already −0.03774 and −0.02539 pp. Trimming moved them to −0.04529 and −0.03486 pp. It helped other RF settings, so we kept it available.

All five new XMC exceedances across both assignments occurred after `upper_limit` restored an upward shift at 24. After removing four observations on each side, the remaining maximum was still 6.36–9.75 standard errors (SE) above the median.

The three preceding rules rarely activated under the fixed training reference. The training IQR was about 0.572 pp. Even the lowest target required a sample SD of at least 0.735 pp and below that IQR for additional trimming. We examined remaining underestimation after upward correction and later stops separately.

## Three nonoverlapping decisions

The [decision function](../../src/residual_adjustment.py) uses the nine-position balanced stopped sample. Group one contains triples using the first position. The median gap subtracts the other group's median from that of group one. Rank probability is the fraction of cross-group comparisons won by group one, counting ties as half.

1. **Hold upper restoration** (`peak_hold`). At 24 boards, require SE ≥ 90% of target and rank probability ≤ 0.85. If the trimmed maximum exceeds the median by more than 6 SE and the median gap is below 4 SE, cancel `upper_limit` and revert to `shape`.
2. **Increase the first-position correction** (`first_gain`). At 24, require an upward shift through `bound` or `supported`, rank probability ≥ 0.9, and a median gap exceeding the training IQR. Increase the upward shift by 25% if the unbiased variance of group one is below a quarter of the other group's variance.
3. **Late skewness** (`late_skew`). At 36 or 48 with `late`, require SE ≤ 0.2 pp, upper range from the mean more than twice the lower range, IQR ≥ half the sample SD and rank probability below 0.75. Average the cubed scores standardized by sample SD, subtract 1.75, clamp to [−1, 1], multiply by SE/4 and add to the estimate.

Keep the previous estimate for an out-of-range correction. Thresholds came from development. The estimator sees no panel or transformation labels, seeds, future data or scoring reference. The 101-position path remains unchanged.

## Fixed XMC2015 reference

Each of 328 synthetic cells uses 20,000 paired trials. Average within XMC, STM32 and TalTech before giving the families equal weight. An exceedance means absolute error strictly above target. Entries give mean RMSE in pp and exceedance percentage.

| Assignment | Previous `margin` | Three rules `residual` | Without `first_gain` |
|---|---:|---:|---:|
| Main 20270218 | 0.15181850 / 7.208252 | 0.15136451 / 7.161898 | 0.15181559 / 7.207341 |
| Replication 20270219 | 0.15240873 / 7.244502 | 0.15194516 / 7.197038 | 0.15240586 / 7.243658 |
| Additional 20270224 | 0.15182162 / 7.236175 | 0.15136416 / 7.188605 | 0.15181886 / 7.235312 |

The first two assignments improved RMSE in 32 and 36 cells and worsened it in 17 and 7. Exceedance improved in 26 each and worsened in 2 and 0. Without `first_gain`, only XMC2016 `light` at 0.2 had a higher RMSE in the main run (+0.00000254 pp). Neither metric worsened in the two subsequent runs under this reference.

### Ablation

Restore one removed rule at a time. Negative values favor restoration. RMSE changes need not add because of the square root.

| Rule restored | Fixed RMSE change (pp) | Fixed exceedance change (pp) | Holdout RMSE change (pp) | Holdout exceedance change (pp) |
|---|---:|---:|---:|---:|
| Hold upper restoration | 0 | 0 | −0.00000064 | −0.000093 |
| Increase first-position correction | −0.00045108 | −0.045444 | −0.00000740 | −0.001852 |
| Late skewness | −0.00000292 | −0.000911 | −0.00000244 | −0.000731 |

Among 13,802 main-run activations, the gain reduced mean signed error from −0.19554 to −0.12046 pp, mostly on XMC. One extra exceedance occurred on RF m4_a `reverse` at 0.4 among the prior 340. Four STM32 targets shared a 24-board sample and mean holdout RMSE rose by 0.00000007 pp.

| Earlier set and comparator | Previous losses | Three-rule losses | Losses without gain |
|---|---:|---:|---:|
| 340 synthetic vs `transfer` | 1 / 0 | 1 / 1 | 1 / 0 |
| 8 P6 vs `transfer` | 0 / 0 | 0 / 0 | 0 / 0 |
| 9 STM32 vs `compact` | 0 / 0 | 0 / 0 | 0 / 0 |
| 9 additional vs `full` | 0 / 0 | 0 / 0 | 0 / 0 |

Losses list RMSE then exceedance, with tie tolerance 10⁻¹². Ablations were planned. The choice to treat omission of gain as a candidate followed the first two assignments. After the [confirmation lock](https://github.com/Kowntaewook/sram-puf-cli/commit/c2f70f81251f55c9a097c7893368747942275aee) an extra assignment gave fixed-reference changes of −0.00000276 ± 0.00000013 pp in RMSE and −0.000863 ± 0.000127 pp in exceedance. These are Monte Carlo SEs from a paired 20-block jackknife.

## Family holdouts and remaining regressions

The [existing split](compact.md) trains on the other two families. Only the last column compares loss counts against `shape`.

| Assignment | Previous `margin` | All three | Without gain | Losses vs `shape`, without gain |
|---|---:|---:|---:|---:|
| Main | 0.18223210 / 12.901473 | 0.18222162 / 12.898798 | 0.18222901 / 12.900650 | 0 / 0 |
| Replication | 0.18292155 / 12.973793 | 0.18291099 / 12.971745 | 0.18291812 / 12.973087 | 1 / 2 |
| Additional | 0.18230605 / 12.942358 | 0.18229569 / 12.940366 | 0.18230277 / 12.941662 | 1 / 0 |

- Both versions removed the original 2/4 losses on each development assignment. On the five named cells, new runs gave 0/0, 0/2 and 0/0. In replication, XMC2016 at half SD and targets 0.4 and 0.5 added one exceedance each (0.005 pp). A separate RMSE loss in the 328 arose on TalTech SRAM at twice SD and target 0.2 in both later runs.
- For the two RF cases, trimming at 24 still added 1 and 2 exceedances against `shape`. At 36 it saved 44 and 33 and at 48 another 5 and 2. Net savings were 48 and 33. Both RMSEs fell despite persistent early underestimation.
- Without gain, both means improved or held on STM32 and improved on XMC and TalTech versus `shape` in all 328 and the 300 excluding bimodality. Against `margin`, the additional run had three RMSE and two exceedance losses. Withholding restoration added an exceedance on XMC `light` at 0.2 and bimodal at 0.5.
- In 28 original cells both holdout candidates matched the previous method. Under fixed training, all three rules improved four cells per metric. On 156 asymmetric holdouts RMSE rose about 0.000000003 pp with unchanged exceedance. Both means fell on the additional 144 and the 28 arctangent cases. Exceedance was unchanged on 56 power cases.

These analyses reuse chips and transformed records. Prior outcomes informed rule design even when the training reference excluded a family. Generalization, physical cost reductions and elimination of bias at every stop remain unresolved.

## CLI and replication

The default compares all three rules against the previous method on the main fixed-reference 328. CSV and JSON are available.

```sh
python3 src/residual.py
python3 src/residual.py --sample check --candidate without_first_gain
python3 src/residual.py --sample confirm --lane holdout --subset focus5 --against shape
python3 src/residual.py --sample dev1 --subset rf2 --view events
python3 src/residual.py --sample dev2 --subset xmc3 --view conditions
python3 src/residual.py --lane holdout --subset other300 --against shape --candidate without_first_gain
python3 src/residual.py --sample replay --against transfer --candidate without_first_gain
python3 src/residual.py --sample prior --subset p6 --against transfer
python3 src/residual.py --sample focus --subset stm9 --against compact
python3 src/residual.py --sample focus --subset extra9 --against full
python3 src/residual.py --against without_late_skew
```

`before_*` and `after_*` denote comparator and candidate. `*_previous_losses` uses `margin` against the same comparator. `margin_no_trim` removes only additional trimming at 24. Use `--against without_first_gain` for an ablation. The action table tracks `old_*` for `shape` to `margin` and `created` or `saved` for the change to all three rules. `mse_delta_pp2` divides the sum of squared-error changes by all trials in that cell. To exclude gain, omit the `first_gain` rows.

An individual run needs 24, 36 or 48 balanced scores in percent and the assignment. The [synthetic example](../../examples/residual_scores.json) activates gain. XMC2015 is the default and `--train` follows the [previous estimator](margin.md).

```sh
python3 src/residual.py --scores examples/residual_scores.json --order 1 2 3 4 5 6 7 8 9
python3 src/residual.py --scores examples/residual_scores.json --order 1 2 3 4 5 6 7 8 9 --candidate without_first_gain
```

The first command below rewrites tables. The integer sets the worker count. The [run manifest](../../results/residual/spec.json) records hashes and seed counts. The 4,166 rows sum to 84.28 million trials including reused assignments.

```sh
python3 src/residual_study.py 4
python3 -m unittest discover -s tests
```
