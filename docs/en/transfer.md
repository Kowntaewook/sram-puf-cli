# Do correction gains persist without XMC2016?

[Experiment reports](README.md) · [Korean edition](../ko/transfer.md)

**Across 292 conditions excluding XMC2016, mean RMSE fell from 0.091292 to 0.090875 percentage points (pp) and target exceedance from 2.0591% to 2.0371%.** Both averages also improved with new random assignments and transformations. P6 exceedance varied by seed. The evidence falls short of consistent gains on both metrics for every device family.

[Plan](validation/TRANSFER_PLAN.md) · [194 fixed cases](../../results/transfer/focus.csv) · [Loss transitions](../../results/transfer/transitions.csv) · [Means and counts](../../results/transfer/summary.csv) · [Panels](../../results/transfer/panels.csv) · [Alternative weights](../../results/transfer/weights.csv)

## Comparators

- [Midpoint](guard.md) (`midpoint`) checks whether earlier improvements persist.
- [Correction at 24 boards](early.md) (`early`) defines the **194 cases** where `evidence` had higher RMSE.
- [Repeat differences and position separation](evidence.md) (`evidence`) immediately precedes `transfer`.

On the [main 340 transformations](../../results/transfer/main.csv), losses to `early` fell from **194 to 21 for RMSE** and **34 to 15 for exceedance**. RMSE losses comprised 193 resolved, 1 persistent and 20 new. Rate losses comprised 30 resolved, 4 persistent and 11 new. Against `evidence` directly, RMSE recorded 277 wins, 17 ties and 46 losses, with 111 wins, 210 ties and 19 losses on rates.

| Set | Mean RMSE (pp) | Mean rate | RMSE losses vs midpoint | Rate losses vs midpoint |
|---|---:|---:|---:|---:|
| 340 synthetic | 0.099858 → 0.099346 | 2.6845% → 2.6529% | 0 → 0 | 3 → 3 |
| Fixed 194 | 0.074328 → 0.073581 | 0.4995% → 0.4604% | 0 → 0 | 1 → 1 |
| Earlier 29 | 0.081481 → 0.081326 | 1.0848% → 1.0693% | 0 → 0 | 0 → 0 |
| [156 asymmetric](../../results/transfer/stress.csv) | 0.104305 → 0.103664 | 3.1242% → 3.0838% | 0 → 0 | 4 → 4 |
| 32 original | 0.107310 → 0.106528 | 3.0536% → 2.9775% | 0 → 0 | 0 → 0 |

Arrows show `evidence → transfer`. Exceedance means absolute error strictly above target. RMSE beat midpoint throughout the 340, the earlier 29 and the 156 asymmetric cases. The three main rate losses to midpoint persisted. Under asymmetry the RF m2_a loss at scale 0.9, coefficient −0.2 and target 0.2 pp disappeared. A new P6 loss by one event appeared at 1.1, 0.35 and 0.2 pp.

## Dependence on XMC2016

Excluding XMC2016, the previous comparison with `early` showed **increases** of 0.000042 pp in mean RMSE and 0.00081 pp in rate. The same comparison now shows **decreases** of 0.000375 and 0.02123 pp. Summing `early − transfer` over the 340, the 292 outside XMC2016 account for 61.9% of the net RMSE reduction and 43.8% of the rate reduction.

| Excluding XMC2016 | Conditions | Mean Δ RMSE (pp) | Mean Δ rate (pp) | New seed Δ RMSE (pp) | New seed Δ rate (pp) |
|---|---:|---:|---:|---:|---:|
| RF m2_a | 52 | −0.000299 | −0.00912 | −0.000298 | −0.00471 |
| RF m2_b | 52 | −0.000447 | −0.00988 | −0.000452 | −0.01529 |
| RF m4_a | 52 | −0.000579 | −0.01477 | −0.000551 | −0.00894 |
| RF m4_b | 52 | −0.000393 | −0.01538 | −0.000358 | −0.01048 |
| P6 | 52 | −0.000045 | −0.00058 | −0.000035 | **+0.00048** |
| STM32 | 32 | −0.000938 | −0.12025 | −0.000954 | −0.11516 |
| **Equal condition weights** | **292** | **−0.000417** | **−0.02203** | **−0.000406** | **−0.01955** |

Differences here are `transfer − evidence`. Negative favors transfer. The four RF configurations share chips. Both metrics also fell when giving the six panels equal weight. Grouping RF and weighting **RF, P6 and STM32 at one-third each** gave RMSE 0.118420 → 0.117949 pp and rate 4.8602% → 4.8158%. Both averages fell in 96 comparisons removing one further panel after removing XMC2016 in each of 16 planned tables. These checks vary evaluation weights only. Training data and chips stayed fixed.

Paired controls changed the default and position moves separately. Most improvement outside XMC2016 came from **changing the default adjustment**.

| 292 conditions | Previous `evidence` | Default change only | Position change only | Both |
|---|---:|---:|---:|---:|
| RMSE (pp) | 0.091292 | 0.090877 | 0.091289 | 0.090875 |
| Exceedance | 2.05909% | 2.03716% | 2.05899% | 2.03705% |

## Diagnosing the 194 conditions

We fixed the [main-run cases](../../results/evidence/main.csv) where moving from `early` to `evidence` raised RMSE. All 194 used nine positions. They include 27 of the 34 rate losses and 18 of the earlier 29.

| Panel | Repeat-difference damping | Position cap | Position boost | Total |
|---|---:|---:|---:|---:|
| TalTech RF m2_a | 40 | 0 | 4 | 44 |
| TalTech RF m2_b | 36 | 0 | 4 | 40 |
| TalTech RF m4_a | 36 | 0 | 1 | 37 |
| TalTech RF m4_b | 36 | 0 | 3 | 39 |
| TalTech P6 | 17 | 0 | 3 | 20 |
| STM32 | 0 | 0 | 4 | 4 |
| XMC2016 | 0 | 6 | 4 | 10 |
| **Total** | **165** | **6** | **23** | **194** |

On paired assignments, we summed squared-error differences (`evidence − early`) by branch and divided by all trials per condition. Each condition counts once under the largest contributor to loss. This identifies a step in the estimator without establishing a physical chip mechanism. In the [attribution table](../../results/transfer/causes.csv), `other` covers paths where the two earlier estimates agreed. Recovery totals include these paths.

- When corresponding scores differed greatly across two blocks, `evidence` reduced some default moves to ⅔. For heavy-tailed RF m2_a at 0.2 pp this happened in 3,164 of 10,000 trials and accounted for about 93% of the MSE increase. The revision reduced RMSE from 0.074792 to 0.073630 pp and exceedances from 69 to 54.
- On XMC2016 both boosting and capping position adjustments caused losses. At SD × 0.5 and target 0.2 pp, boosting raised the rate by 0.96 pp and the cap by 0.03 pp. In other cases with strong rank separation the cap curtailed useful moves.

## Adjustment after stopping

The [rule](../../src/transfer_adjustment.py) applies at 24 boards with a recorded nine-position schedule. A zero IQR, the existing upper-tail branch or an out-of-range skip preserves the previous result. Here `clip` restricts a value to [0, 1], and SE is the standard error at stopping.

1. **Default adjustment.** With no extra position move, divide the span from the third to the 22nd sorted score by the full range to get k. Multiply the `early` adjustment by `1 + 0.5 × clip(5 × (0.95 − k))`. Longer extremes increase the weight of the default. Retain repeat-difference damping if already active and the original adjustment magnitude is below SE/8.
2. **Remove the extra cap.** Compare the eight boards sharing the designated position with the other 16. Count ties as half. If the designated group wins at least 126 of the 128 comparisons, lift the `evidence` cap and restore the `early` move.
3. **Reduce the boost.** Let z be the sample mean minus the mean trimmed by four per end, divided by SE. Let g be the difference in group medians and W the XMC2015 IQR. Reverse the fraction `clip(4 × (z − 0.5)) × clip(3 − 4g/W)` of the extra boost from `evidence`. This reduces the boost when upper extremes raise the mean and group medians differ little.

Reject candidates outside the observed range. Decisions use neither chip name nor full reference. **The historical XMC2015 constants remain fixed.** Unknown schedules, stops at 36 or 48 boards and the 101-boot reference retain the previous behavior.

## Checks after freezing the rule

We fixed the formula and plan at [674812d](https://github.com/Kowntaewook/sram-puf-cli/commit/674812dd489f8e11be880744b697f35499c45ea5). Comparing formulas while examining assignment-level errors on `main` and `stress` introduces selection bias in both tables. We ran the following three checks after freezing the rule and made no subsequent adjustments.

| Additional evaluation | Conditions excluding XMC2016 | Mean RMSE (pp) | Mean rate | RMSE losses vs midpoint, all conditions | Rate losses vs midpoint, all conditions |
|---|---:|---:|---:|---:|---:|
| [Main replay](../../results/transfer/replay.csv) | 292 | 0.091356 → 0.090950 | 2.0724% → 2.0528% | 0 → 4 / 340 | 31 → 25 / 340 |
| [Asymmetry replay](../../results/transfer/asymmetry.csv) | 140 | 0.095220 → 0.094546 | 2.3990% → 2.3586% | 0 → 0 / 156 | 6 → 6 / 156 |
| [Changed spacing of center and tails](../../results/transfer/radial.csv) | 92 | 0.092806 → 0.092221 | 2.1545% → 2.1173% | 0 → 0 / 104 | 4 → 4 / 104 |

- The main replay beat `early` on RMSE for 193 of the fixed 194. On this seed, `evidence` actually lost to `early` in 185 conditions. Of these, 177 recovered and 8 persisted. Another 13 appeared, leaving 21. The fixed list and the seed-specific list differ.
- All four replay RMSE losses against midpoint involved **P6 at twice the SD** and belonged to the earlier 29. All four targets used the same 20,000 assignments and stopped at 24 boards, yielding identical RMSE. The MSE difference of 0.00000279 pp² was smaller than the paired Monte Carlo standard error (MCSE) of 0.00001607 pp². These four outcomes share one underlying comparison.
- The new transformation maps standardized u to `u + a u/(1 + |u|)` and restores the original mean and b times the original SD. Here a = ±0.6 and b = 0.9 or 1.1. [Two of 28 combinations](../../results/transfer/audit.csv) exceeded the physical score range.

### P6 follow-up

After viewing the replay we added a [separate analysis](../../results/transfer/p6.csv). Seed 20270104 used 500,000 trials per target at twice the P6 SD and 100,000 per condition for the other 48. We report it separately from planned statistics.

| SD × 2 | Midpoint | early | evidence | transfer |
|---|---:|---:|---:|---:|
| RMSE (pp) | 0.094916 | 0.094739 | 0.094759 | 0.094843 |
| Exceedance at 0.2 pp | 3.4354% | 3.3908% | 3.3962% | 3.4034% |

The RMSE loss against midpoint did not recur in 500,000 trials. Relative to `evidence`, MSE increased by 0.00001596 pp² with paired SE 0.00000088 pp², **consistent with an excessive default adjustment on this distribution**. The rate increase of 0.0072 pp at target 0.2 pp was about 1.1 times its SE of 0.00639 pp.

Across all 52 P6 conditions, `evidence → transfer` gave RMSE 0.049042 → 0.049004 pp and rate 0.07808% → 0.07832%. All four original P6 targets tied the previous rate in the main run. Rate gains on P6 were inconsistent.

## Remaining risks and scope

- The persistent case among the 194 was doubled-SD P6 at 0.4 pp. The 20 new RMSE losses included 10 doubled-SD, 7 bimodal, 2 upper expansion and 1 SD × 1.05 conditions. Changing only the default caused all 20. Changing only position moves produced none.
- The largest loss against `evidence` occurred on bimodal XMC2016 at 0.5 pp, with RMSE 0.291981 → 0.298608 pp and rate 8.42% → 9.16%. Outside XMC2016 it was doubled-SD RF m4_b at 0.2 pp, with 0.139150 → 0.140508 pp and 15.22% → 15.66%.
- Among the 292 without XMC2016, RMSE recorded 257 wins, 4 ties and 31 losses against `evidence`. Rates recorded 85 wins, 195 ties and 12 losses. Counting paired differences above 1.96 SEs in magnitude gave 240 MSE wins and 23 losses, and 42 rate wins and 3 losses. This heuristic omits multiple-comparison and shared-assignment dependence adjustments.
- `*_gain_pp2` and `*_gain_pp` subtract new losses from comparator losses. Positive means improvement. `*_mcse_pp2` and `*_mcse_pp` quantify Monte Carlo variation in paired MSE and rate differences only. Uncertainty about other chips remains.
- We reproduced midpoint, `early`, `evidence` and stopping counts on 3,300 combinations. Planned comparisons covered 74.32 million trials in 3,932 combinations, and the P6 follow-up added 6.8 million in 52. The total of 81.12 million counts simulations by target and reuses public records. New devices require independent validation.

## CLI reproduction

```sh
python3 src/transfer.py --view regressed194 --format csv
python3 src/transfer.py --view causes --target-rmse 0.2
python3 src/transfer.py --view new-loss --against early
python3 src/transfer.py --view panels --sample replay
python3 src/transfer.py --view weights --sample radial
python3 src/transfer.py --view without-xmc --sample asymmetry
python3 src/transfer.py --view summary --sample p6
python3 src/transfer.py --scores examples/joint_scores.json --reference 9 --order 3 4 5 7 2 6 8 1 9
python3 src/transfer_study.py
python3 -B -m unittest discover -s tests
```

Queries read stored tables. `--view losses` and `--view new-loss` select conditions qualifying on either metric. The comparator defaults to `early`. Choose `--against midpoint` to change it. Supply `--order` only when actual positions are known. `transfer_study.py` verifies the [locked hashes](../../results/transfer/spec.json) before regenerating the experiment and tables.
