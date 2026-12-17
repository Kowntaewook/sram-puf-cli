# Adjusting 24-board estimates for high variance and concentration near the extremes

[Experiment reports](README.md) · [Korean edition](../ko/damping.md)

**On 340 synthetic conditions, losses against `early` fell from 21 to 5 for RMSE and from 15 to 6 for exceedance.** A million new assignments on P6 with doubled SD also reduced RMSE and exceedance at target 0.2 percentage points (pp) relative to `transfer`. However, 110 of the 340 conditions had higher RMSE than `transfer`.

[Plan](validation/DAMPING_PLAN.md) · [Fixed conditions](../../results/damping/focus.csv) · [Branch attribution](../../results/damping/causes.csv) · [Loss changes](../../results/damping/transitions.csv) · [Averages and comparison counts](../../results/damping/summary.csv) · [Panels](../../results/damping/panels.csv)

## Preserving earlier gains

Arrows indicate `transfer → damping`. The last two columns count conditions with higher error than midpoint on the same assignments. We report new random assignments separately below.

| Development set | Mean RMSE (pp) | Mean exceedance | RMSE losses vs midpoint | Rate losses vs midpoint |
|---|---:|---:|---:|---:|
| [340 synthetic](../../results/damping/main.csv) | 0.099346 → 0.098288 | 2.6529% → 2.5762% | 0 → 0 | 3 → 3 |
| Earlier 29 to preserve | 0.081326 → 0.081265 | 1.0693% → 1.0641% | 0 → 0 | 0 → 0 |
| Current union of 29 losses | 0.136344 → 0.134186 | 7.4988% → 7.3173% | 0 → 0 | 0 → 0 |
| 292 excluding XMC2016 | 0.090875 → 0.089753 | 2.0371% → 1.9597% | 0 → 0 | 3 → 3 |
| [156 asymmetric](../../results/damping/stress.csv) | 0.103664 → 0.103641 | 3.0838% → 3.0825% | 0 → 0 | 4 → 4 |
| 32 original | 0.106528 → 0.106489 | 2.9775% → 2.9715% | 0 → 0 | 0 → 0 |

Of 21 RMSE losses to `early`, 16 disappeared with no new losses. Of 15 rate losses, 10 disappeared and 5 persisted. One extra event on STM32 at SD × 0.5 and target 0.5 pp brought the count to six.

| Remaining losses vs `early` | RMSE targets (pp) | Rate targets (pp) |
|---|---|---|
| RF m2_a, lighter tails for chip means and lower expansion | None | 0.2 each |
| RF m2_b, SD × 2 | 0.2 | None |
| RF m4_a and m4_b, SD × 2 | 0.2 each | 0.2 each |
| STM32, upper expansion | 0.2, 0.3 | 0.3 |
| STM32, SD × 0.5 | None | 0.5, new |

## Locating the errors

We separated the 32 originals from the 340 synthetic conditions in the [48fc990 reference table](../../results/transfer/main.csv). We compared [the 24-board rule](early.md) `early`, [the previous rule](transfer.md) `transfer`, and the new `damping`. We also checked [midpoint](guard.md) to assess earlier gains.

Seven of the 21 RMSE and 15 rate losses overlap. The current `union29` shares six conditions with the earlier `focus29`. For each branch, sum paired differences in squared error (`transfer − early`) and divide by all trials in that condition. The largest positive contribution identifies the main source of loss.

- **Amplifying the default move (`spread`) contributed the largest loss in all 21 RMSE cases.** Eleven involved doubled SD, seven were bimodal, and three involved STM32 upper expansion or SD × 1.05. Some samples retained the same amplification after crossing a range threshold that changed the underlying formula.
- **Across 15 rate losses**, 719 trials passed under `early` and exceeded under `transfer`. Of these, 664 underestimated and 55 overestimated. The `spread` branch created 702 events and resolved 266. The largest net increase came from default amplification in 11 conditions, repeat-difference damping in 2 and position boosting in 2. Counts are by target and can share assignments.
- All 328 new exceedances on bimodal XMC2016 at target 0.4 pp were underestimates. Some bimodal RF misses had SE near 0.07 pp, making them hard to detect from variance alone.

## Automatic adjustment

Inputs are the 24 observed scores at stopping, the balanced nine-position schedule and historical XMC2015 constants. The function receives no chip or transform name or scoring reference. Stops at 36 or 48, the 101-boot reference, missing schedules and existing extra position moves remain unchanged. Ranks are ascending. W denotes the XMC2015 interquartile range (IQR).

1. **Recompute the center.** Reapply the previous central formula to `spread` samples with range ≥ 3.5W and < 6W and IQR strictly between 30% and 50% of that range. The earlier formula switched to another default here.
2. **Adjust for variance.** For IQR above 1.5W, reduce the weight of the default move by up to half according to center width and SD. Include the difference between the midpoint of the third and 22nd scores and the median. Above SD 2W, reduce this adjustment’s weight and give the midrange a small weight. A position rank contrast above 0.85 triggers further adjustment.
3. **Handle concentration near both ends.** Reduce the existing correction weight when the span from the third to the 22nd score exceeds 97.5% of the full range and IQR exceeds 40% of the range. At maximum strength, use 45% sample mean and 55% midrange. This signal alone cannot establish how many modes the distribution has.

The [implementation](../../src/damping_adjustment.py) rejects out-of-range estimates. Replacing the default can increase the actual movement or reverse its direction. [Stage controls](../../results/damping/stages.csv) record central recomputation alone (`center`), through variance adjustment (`scale`) and the final `damping`. Counts per row identify only the final branch.

## P6 reproducibility

Across the 52 main P6 conditions, mean RMSE changed 0.048800 → 0.048477 pp and mean rate 0.07846% → 0.07692%. Both P6 averages fell under all eight seeds repeating the main 340. These seeds resample the same chips.

| 52 P6 conditions | Mean RMSE (pp) | Mean rate |
|---|---:|---:|
| [Previous large repeat](../../results/damping/p6.csv) | 0.049004 → 0.048669 | 0.07832% → 0.07717% |
| [Large repeat with new seed](../../results/damping/p6check.csv) | 0.049205 → 0.048867 | 0.07961% → 0.07852% |

### Simple controls at twice the SD

On the earlier 500,000 draws, we either halved the `spread` move or reverted that branch alone to `early`. These [diagnostic controls](../../results/damping/controls.csv) reuse the same paths. Simply halving the move lowered RMSE but raised exceedance at target 0.2 pp.

| Method | RMSE (pp) | Exceedance at 0.2 pp |
|---|---:|---:|
| Previous `transfer` | 0.094843 | 3.4034% |
| Halve every spread move | 0.094784 | 3.4088% |
| Restore pre-amplification move | 0.094764 | 3.3966% |
| New `damping` | **0.094601** | **3.3530%** |

### One million new assignments

All four targets shared one million assignments stopping at 24. Thus **RMSE 0.094976 → 0.094733 pp** represents one comparison. On those paths midpoint gave 0.095048 pp and `early` 0.094871 pp. MSE fell by 0.00004612 pp² against `transfer`, with paired Monte Carlo standard error (MCSE) 0.00000071 pp².

| Target (pp) | Previous rate | Revised rate | Resolved | New | SE of difference (pp) |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 3.4557% | **3.4102%** | 918 | 463 | 0.00372 |
| 0.3 | 0.1390% | **0.1338%** | 74 | 22 | 0.00098 |
| 0.4 | 0.0021% | 0.0020% | 2 | 1 | 0.00017 |
| 0.5 | 0% | 0% | 0 | 0 | 0 |

At target 0.2 pp the net reduction was 455 events. At 0.4 pp the one-event difference was smaller than its SE. Across all 52 P6 conditions, 32 had lower RMSE than `transfer` and 16 higher. Four rates improved and 48 tied. Rates still exceeded midpoint in 19.

## Changing variance and shape

These condition means show `transfer → damping`.

| Main transformations | RMSE (pp) | Rate | RMSE losses vs previous | Rate losses vs previous |
|---|---:|---:|---:|---:|
| 20 with SD × 2 | 0.140237 → 0.139315 | 4.5111% → 4.4443% | 0 | 0 |
| 28 bimodal | 0.114459 → 0.103297 | 5.0234% → 4.2479% | 0 | 0 |

Mean RMSE across 28 bimodal conditions was 0.114459 pp after central recomputation, 0.113162 pp after variance adjustment and 0.103297 pp after handling the extremes. Which stage mattered varied by panel. On bimodal XMC2016 at target 0.4 pp, RMSE fell from 0.277442 to 0.264420 pp and exceedance from 14.846% to 12.732%. The last branch was `wide` in 14,632 trials and `peaks` in 5.

### Checks after freezing the rule

| New evaluation | Mean RMSE (pp) | Mean rate | RMSE losses vs midpoint | Rate losses vs midpoint |
|---|---:|---:|---:|---:|
| [340 main replay](../../results/damping/trial.csv) | 0.099765 → 0.098706 | 2.6873% → 2.6116% | 4 → 0 | 12 → 9 |
| [156 asymmetric replay](../../results/damping/skew.csv) | 0.103736 → 0.103713 | 3.1073% → 3.1060% | 0 → 0 | 4 → 4 |
| [144 additional distributions](../../results/damping/peaks.csv) | 0.132538 → 0.127610 | 5.8329% → 5.4539% | 13 → 4 | 28 → 20 |

- On the main replay, losses against the same seed’s `early` fell 24 → 5 for RMSE and 20 → 11 for rate. The original 29 had zero RMSE and two rate losses against midpoint.
- New transformations set SD to 1.25 or 1.75 times its original value, using standardized u unchanged or transformed by tanh(2u) or tanh(4u), and restored the original mean. [Six of 42 combinations](../../results/damping/audit.csv) exceeded the valid range.
- All four new RMSE losses to midpoint involved RF m4_b at SD × 1.75 with tanh(2u). The revision beat `transfer` but trailed midpoint by 0.000005–0.000007 pp.

### Regressions against the previous rule

Across 340 synthetic conditions against `transfer`, RMSE recorded **164 wins, 66 ties and 110 losses**. Exceedance recorded **72 wins, 254 ties and 14 losses**. Both improved in 68 and worsened in 8.

- RF accounted for 97 of the 110 RMSE losses. The median increase was 0.00000593 pp. The largest was 0.000303 pp on XMC2016 at SD × 0.5 and target 0.5 pp. The largest rate increase was 17.67% → 17.80% on light-tailed XMC2016 at 0.3 pp.
- Of the 110 losses, 46 had paired MSE differences above 1.96 SEs. A fresh main replay also showed 133 RMSE losses against the previous rule. Simulation noise alone is unlikely to explain all of them.
- Removing doubled-SD and bimodal cases left 292 conditions. Both means fell slightly, by 0.000099 pp for RMSE and 0.01036 pp for rate. This subset differs from the 292 excluding XMC2016.

## Scope and reproduction

Before the [rule and plan freeze](https://github.com/Kowntaewook/sram-puf-cli/commit/bdec22ab67c8a21df8d4481ef32ce2e7449231cf) we explored thresholds and multipliers on existing `main`, `stress` and `p6` assignments. This introduces selection bias in development results. We kept the formula fixed through later seeds and transformations.

We verified four previous methods and stopping counts over 3,984 existing combinations. Including 724 new combinations gave **101.92 million trials** over 4,708 combinations. Targets reuse assignments and four RF configurations share chips. Counts of trials and conditions cannot represent independent chips. Generalization to new device families remains unverified.

RMSE is in pp. Exceedance is the percentage of trials with absolute error strictly above target. Means weight conditions equally. The tie tolerance is 10⁻¹². `*_gain_pp2` and `*_gain_pp` give comparator minus revised MSE and rates. Positive means improvement. `*_mcse_pp2` and `*_mcse_pp` give paired MCSEs without adjustments for multiple comparisons or uncertainty across chip populations.

```sh
python3 src/damping.py --view rmse21
python3 src/damping.py --view rate15
python3 src/damping.py --view union29 --format csv
python3 src/damping.py --view causes --target-rmse 0.2
python3 src/damping.py --view new-loss --sample trial
python3 src/damping.py --sample p6 --view controls
python3 src/damping.py --sample p6check --view sd2
python3 src/damping.py --sample peaks --view stages
python3 src/damping.py --sample skew --view losses --against midpoint
python3 src/damping.py --scores examples/joint_scores.json --reference 9 --order 3 4 5 7 2 6 8 1 9
python3 src/damping_study.py
python3 -B -m unittest discover -s tests
```

Queries read stored tables. `losses` and `new-loss` show conditions qualifying on either metric, using `early` as the default comparator. Omit `--order` if the actual assignment is unknown. `damping_study.py` checks [locked input hashes](../../results/damping/spec.json) and regenerates all tables and diagnostic controls.
