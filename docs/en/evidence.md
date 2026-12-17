# Testing a 24-board adjustment using repeated scores and position groups

[Experiment reports](README.md) · [Korean edition](../ko/evidence.md)

**Against [midpoint](guard.md), the new rule retained lower RMSE across all 340 main transformations and cut exceedance losses from 7 to 3. In 156 asymmetric conditions RMSE losses fell from 8 to 0 and rate losses from 10 to 4.** Yet RMSE rose against the [previous rule](early.md) in 194 of the 340. Some seeds also produced more exceedance losses.

[Plan](validation/EVIDENCE_PLAN.md) · [22 fixed conditions](../../results/evidence/focus.csv) · [Branch attribution](../../results/evidence/causes.csv) · [Changes in losses](../../results/evidence/transitions.csv) · [Summary](../../results/evidence/summary.csv) · [Panels](../../results/evidence/panels.csv)

## Comparison sets

We fixed the seven exceedance losses in the [previous version](https://github.com/Kowntaewook/sram-puf-cli/commit/99257b16c450734422832ff9ab66ae14d3f1ccc0) of the 340 synthetic conditions. Two overlap with the earlier 29, both on P6 with doubled SD at targets 0.2 and 0.4 percentage points (pp). We report the 32 originals separately. In the `stress` experiment varying asymmetry and SD, the eight RMSE and ten rate losses overlap in three conditions, leaving 15. The two tables therefore track **7 + 15 = 22 conditions**.

All methods shared boards, position assignments and stopping points. We computed RMSE and the fraction of absolute errors strictly above target for each condition and gave conditions equal weight. Lower values indicate improvement. A resolved loss includes a tie.

| Set | RMSE losses vs midpoint | Rate losses vs midpoint | Mean RMSE (pp) | Mean rate |
|---|---:|---:|---:|---:|
| [340 main transformations](../../results/evidence/main.csv) | 0 → 0 | 7 → 3 | 0.099866 → 0.099858 | 2.6945% → 2.6845% |
| Earlier 29 | 0 → 0 | 2 → 0 | 0.081628 → 0.081481 | 1.0959% → 1.0848% |
| Fixed 7 | 0 → 0 | 7 → 3 | 0.077440 → 0.077468 | 0.5209% → 0.5146% |
| [156 asymmetric transformations](../../results/evidence/stress.csv) | 8 → 0 | 10 → 4 | 0.104514 → 0.104305 | 3.1596% → 3.1242% |
| Fixed 8 RMSE losses | 8 → 0 | 3 → 1 | 0.047835 → 0.047594 | 0.01375% → 0.00375% |
| Fixed 10 rate losses | 3 → 0 | 10 → 3 | 0.066138 → 0.065790 | 0.7160% → 0.6720% |
| 32 original | 0 → 0 | 1 → 0 | 0.107189 → 0.107310 | 3.0331% → 3.0536% |

Arrows show `early → evidence`. Against midpoint, 165 of the 340 improved both metrics, 172 lowered RMSE and tied on rates, and 3 raised rates. **All 29 earlier conditions beat midpoint on RMSE, with 9 lower rates and 20 ties.** Against the previous rule, those 29 gave 11 RMSE wins and 18 losses, with 7 rate wins, 20 ties and 2 losses.

## Failure analysis

### Seven main exceedance losses

| Panel and transform | Target (pp) | Midpoint | Previous | Revision | Main source of previous loss |
|---|---:|---:|---:|---:|---|
| RF m2_a, SD × 1.05 | 0.3 | 0.02% | 0.03% | 0.02% | 1 overestimate despite cap |
| RF m2_b, bimodal | 0.3 | 0.01% | 0.02% | 0.02% | 1 overestimate after central adjustment |
| RF m4_a, reflected | 0.3 | 0.03% | 0.05% | 0.03% | 3 created after capping, 1 resolved elsewhere |
| RF m4_a, reflected | 0.4 | 0% | 0.004% | 0.002% | 2 created by large position adjustments |
| P6, lower expansion | 0.2 | 0% | 0.01% | 0.01% | 1 overestimate after position adjustment |
| P6, SD × 2 | 0.2 | 3.52% | 3.53% | 3.52% | 30 created and 29 resolved |
| P6, SD × 2 | 0.4 | 0% | 0.002% | 0% | 1 underestimate in the default without an extra position move |

Trials numbered 50,000 at target 0.4 pp and 10,000 elsewhere. **Four conditions tied midpoint** after revision. Each of the remaining three exceeded midpoint by one event. No new loss appeared in the 340. Five rates improved against the previous rule and two tied.

### Eight RMSE losses under asymmetry

All eight came from TalTech P6 with asymmetry coefficient −0.2. Every trial stopped at 24 boards, so each SD factor reused one set of estimates at four targets.

| SD multiplier | Midpoint RMSE | No position move | Previous | Cap only | Revision |
|---|---:|---:|---:|---:|---:|
| 0.9 | 0.042952 | 0.042711 | 0.043034 | 0.042837 | 0.042840 |
| 1.1 | 0.052497 | 0.052202 | 0.052635 | 0.052340 | 0.052348 |

RMSE is in pp. At both scales the default estimate beat midpoint until the additional upward move erased the gain. The **previous capped branch** contributed 89.3% and 89.2% of the MSE increases from the extra move. Even with strong rank contrast, an upward move worsens an already positive error. Actual error direction is known only at scoring.

### Ten exceedance losses under asymmetry

- **Seven P6 conditions.** The 17 events where midpoint passed and the previous rule failed came from just three assignments, numbered 2480, 3115 and 7971 using one-based indexing. All were overestimates after capping. Six conditions now tie midpoint. One excess event remains at scale 1.1, coefficient −0.2 and target 0.2 pp.
- **Two RF conditions.** Both used target 0.3 pp, with m2_a at 1.1 and −0.2, and m4_a at 0.9 and 0.175. Each had one overestimate from position adjustment and retained one more exceedance than midpoint.
- **One XMC2016 condition.** At 0.9, 0.175 and 0.3 pp, all 553 new events against midpoint were underestimates at 24 boards. Subtracting 543 resolved events left 10 extra. Changing only the cap raised the rate from 6.86% to 7.33%. The full revision removed 75 previous events and added 47, reaching **6.58%** against midpoint’s 6.76%.

Of the ten fixed conditions, one beat midpoint, six tied and three lost. **One new loss** appeared on RF m2_a at 0.9, −0.2 and 0.2 pp, moving from 0.38% for both comparators to 0.39%. Each of the four losses across the 156 conditions exceeded midpoint by one event.

## Adjustment

The [revision](../../src/evidence_adjustment.py) changes only scheduled nine-position samples stopping at 24 boards. Strong upper-tail correction, skips outside the observed range, 36- or 48-board stops, the 101-boot reference and scores-only calculations remain unchanged. Decisions use no panel or transform name, seed or full reference.

1. **Direction and repeated scores.** For a range below five historical XMC2015 IQRs, compare corresponding scores in the two 12-board blocks. If the median of the 12 absolute differences exceeds the sample IQR and the default adjustment moves farther from the midrange, reduce that move to two-thirds.
2. **Limit upward position moves.** Subtract the 12th smallest score among the other 16 boards from the third smallest among the eight sharing the assigned position. For overlapping groups or IQR at least 37.5% of the full range, cap the extra move at one SE. Allow up to 0.25 pp more for large group differences and a narrow center.
3. **Strengthen small moves with supporting evidence.** Only when the previous rule selected a position adjustment, use the group gap, group median absolute deviations and ratio of the range after dropping two scores per end to the full range. With separated groups and influential extremes, move toward a candidate of 0.125–0.2 pp, subject to the cap and observed range.

The diagnostic `base` removes the extra position move. `cap` applies only step 2. These differ from the earlier `body` control. In the [attribution table](../../results/evidence/causes.csv), `base_loss_pp2` plus `round_loss_pp2` gives the previous rule’s squared-error contribution relative to midpoint, summing by branch and dividing by all trials in the condition. `early_created_trials` gives one-based trial numbers within the seed.

## Other seeds and distributions

We explored several caps and weights on main and asymmetric data before the [rule freeze](https://github.com/Kowntaewook/sram-puf-cli/commit/3b966bcc31c4200f6d7139b7082d13f94daf9696). We verified both comparators’ RMSE, rates and stopping counts across the earlier 2,668 combinations. The final three runs below followed the freeze. Overall we compared 62.72 million trials across 3,300 condition–seed combinations.

| Run | Conditions | RMSE losses | Rate losses | Mean RMSE (pp) | Mean rate |
|---|---:|---:|---:|---:|---:|
| [repeat](../../results/evidence/repeat.csv) | 340 | 0 → 0 | 10 → 11 | 0.100210 → 0.100241 | 2.7062% → 2.7010% |
| [confirm](../../results/evidence/confirm.csv) | 340 | 0 → 0 | 20 → 16 | 0.100596 → 0.100625 | 2.7607% → 2.7538% |
| [check](../../results/evidence/check.csv) | 340 | 0 → 0 | 17 → 22 | 0.100108 → 0.100103 | 2.7373% → 2.7287% |
| [precision](../../results/evidence/precision.csv) | 340 | 0 → 0 | 19 → 23 | 0.099935 → 0.099938 | 2.7200% → 2.7112% |
| [New main seed, replica](../../results/evidence/replica.csv) | 340 | 0 → 0 | 16 → 15 | 0.100311 → 0.100303 | 2.7420% → 2.7321% |
| [New asymmetry seed, recheck](../../results/evidence/recheck.csv) | 156 | 0 → 0 | 10 → 10 | 0.104068 → 0.103867 | 3.1513% → 3.1140% |
| [New nonlinear transformation, curve](../../results/evidence/curve.csv) | 104 | 1 → 0 | 5 → 4 | 0.099980 → 0.099932 | 2.6418% → 2.6359% |

- **All six main runs beat midpoint on RMSE across all 340 conditions.** Mean rates also beat the previous rule, but loss counts rose in three runs. The uniform 50,000-trial repeat retained all 19 old rate losses and added 4.
- Both extra seeds used 20,000 trials per condition. On the new asymmetry seed the previous method already had zero RMSE losses, and all ten rate losses persisted. Development gains in loss counts did not repeat.
- The new transformation added `a u²/(1 + u²)` to standardized score u before restoring the mean and adjusting SD. [Two of 28 combinations](../../results/evidence/audit.csv) produced negative scores. The other 26 used four targets and 10,000 trials each. XMC2016 at scale 0.85 and coefficient 0.45 had revised rates of 11.54% and 5.83% at 0.2 and 0.3 pp, exceeding midpoint by 1.52 and 1.82 pp.
- Earlier additional sets retained RMSE loss counts of 5, 3, 3 and 1 on `extra`, `fresh`, `new` and `holdout`. Rate losses changed 12 → 11, 5 → 8, 6 → 7 and 7 → 9.

## What averages conceal

**Against the previous rule on the main 340, RMSE had 106 wins, 40 ties and 194 losses. Exceedance had 45 wins, 261 ties and 34 losses.** Both worsened in 27 conditions. At XMC2016 SD × 0.5 and target 0.2 pp, RMSE rose from 0.101425 to 0.105879 pp and the rate from 3.47% to 4.46%. At SD × 0.75 and target 0.2 pp, rates were 6.83% for the previous method, 7.72% with only the cap and 6.79% with the full revision.

The [panel breakdown](../../results/evidence/panels.csv) shows the importance of XMC2016 to the overall gain. Here **revision minus previous** gives negative values for improvements. The final row pools conditions from other panels separately.

| Set | Main Δ RMSE (pp) | Main Δ rate (pp) | Asymmetric Δ RMSE (pp) | Asymmetric Δ rate (pp) |
|---|---:|---:|---:|---:|
| XMC2016 | −0.000310 | −0.075708 | −0.002250 | −0.350000 |
| P6 | −0.000007 | −0.000231 | −0.000141 | −0.006667 |
| All except XMC2016 | +0.000042 | +0.000808 | +0.000025 | +0.000571 |

CSV columns `early_gain_pp2`, `midpoint_gain_pp2` and `*_gain_pp` use the opposite direction, comparator minus revision, for MSE and rates. `*_mcse_*` divides the sample SD of paired differences by the square root of the trial count. Remaining main and asymmetric rate losses were within 1.96 Monte Carlo standard errors. The two nonlinear XMC2016 cases exceeded that threshold. These comparisons lack multiplicity correction and cannot establish equal risks for rare events.

The same chips appear under multiple seeds and targets. Counts, means and panel differences can disagree. The original CLI remains available alongside an experimental CLI. Independent validation on new chips remains outstanding.

## Run the CLI

```sh
python3 src/evidence.py --view main7
python3 src/evidence.py --view stress8
python3 src/evidence.py --view stress10 --sample recheck
python3 src/evidence.py --view focus29 --sample replica
python3 src/evidence.py --sample stress --view causes --format csv
python3 src/evidence.py --sample stress --view new-loss
python3 src/evidence.py --sample curve --view losses --format json
python3 src/evidence.py --scores examples/joint_scores.json --reference 9 --order 3 4 5 7 2 6 8 1 9
python3 src/evidence_study.py
python3 -m unittest discover -s tests
```

`main7`, `stress8` and `stress10` are fixed development lists. `losses` shows actual losses to midpoint for the selected run, including originals when present. `new-loss` selects those absent for the previous method in that run. `resolved` includes ties, `retained` marks persistent losses, `new` marks new losses and `clear` means neither method lost.

Repeat the balanced 12-board order for individual scores. The example schedule applies only to its file. Omit `--order` without a recorded assignment. The last two commands reproduce the experiment and run tests.
