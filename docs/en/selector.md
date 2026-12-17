# Choosing between two corrections after stopping at 24 boards

[Experiment reports](README.md) · [Korean edition](../ko/selector.md)

**The selector resolved 92 of 97 earlier RF losses on RMSE.** Of the 97, 84 beat `transfer`, 8 tied and 5 still trailed. Across 208 RF conditions with 100,000 new assignments each on the same chips, the selector also had lower mean RMSE and exceedance than either candidate. The difference from the previous method was small, with 95 fewer exceedances in 20.8 million trials.

| Method on 208 RF conditions with new assignments | Mean RMSE (pp) | Mean exceedance |
|---|---:|---:|
| Earlier [transfer](transfer.md) | 0.08102316 | 0.760442% |
| Previous [damping](damping.md) | 0.08054541 | 0.746942% |
| Reverse all final central recomputations | 0.08053491 | 0.746981% |
| Check only central movement direction | 0.08053224 | 0.746851% |
| **Automatic [selector](../../src/selector_adjustment.py)** | **0.08052584** | **0.746486%** |

In the [control comparison](../../results/selector/controls.csv), reversing all final central recomputations lowered RMSE against the previous method but added eight exceedances. Checking direction removed 19 events, and adding high-variance checks removed 95 in total. In the fixed 97 RF conditions, the direction check alone matched the final method. The additional effect of the high-variance checks came from the other 111.

[Fixed plan](validation/SELECTOR_PLAN.md) · [116 conditions](../../results/selector/focus.csv) · [Contributions by branch](../../results/selector/causes.csv) · [Summary](../../results/selector/summary.csv) · [Loss transitions](../../results/selector/changes.csv) · [Panels](../../results/selector/panels.csv) · [Resampling uncertainty](../../results/selector/uncertainty.csv)

## Sources of RF losses

In the [main 340 transformations](../../results/damping/main.csv), `damping` trailed `transfer` in 110 conditions for RMSE and 14 for exceedance. Eight overlapped, leaving 116 for attribution. RF denotes four TalTech configurations on shared chips. Of 208 RF conditions, the 97 RMSE losses included 27 m2_a, 24 m2_b, 36 m4_a and 10 m4_b. Collapsing across targets leaves 28 panel–transformation combinations.

**Recomputing the center was the largest contributor in 96 of 97 RF losses.** For each assignment we computed successive changes in squared error after central recomputation, variance adjustment and handling concentration near the extremes. We divided each stage’s total by the condition’s full trial count. Contributions sum to `damping` MSE minus `transfer` MSE. The largest positive contribution defines the main source of loss. This decomposition depends on calculation order and cannot identify physical chip mechanisms.

- In 77 conditions, subsequent variance adjustment offset some loss. Across the 97, summed MSE changes were +0.00026577 pp² for central recomputation and −0.00012284 pp² for variance adjustment. Counting only the last branch misses trials that passed through both.
- The remaining case was m4_a at SD × 0.5 and target 0.4 pp. Handling concentration near the extremes raised RMSE by about 0.000000024 pp. Of the 97, 40 had paired MSE losses exceeding 1.96 Monte Carlo standard errors.
- Only four of the five RF rate losses coincided with RMSE losses. All five added one net event each. Across the 97, increases and decreases canceled, giving both methods mean exceedance of 0.171567%.

The [branch table](../../results/selector/causes.csv) counts 31,491 cases where central recomputation was the last branch and reduced the adjustment without reversing its direction. The sum of their condition-level MSE contributions was +0.00031175 pp². The 6,348 cases with a larger move in the same direction contributed −0.00004279 pp². Counts include assignments scored at several targets. Reversing all central recalculations would also remove useful moves.

## Selection after measurement

The [selector](../../src/selector_adjustment.py) changes results only for **scheduled nine-position samples stopping at 24 boards**, where the candidates can differ. Each candidate subtracts its own adjustment from the same observed mean. Evaluation against the full reference happens only after selection. Inputs exclude panel names, transform names, target-specific coefficients and ground truth.

| Information available at stopping | Selection |
|---|---|
| Adjustments agree | Common result `same` |
| Final branch recomputed the center and the change in estimate points in the direction from the mean toward the midrange | `transfer` · `outward` |
| Final branch adjusted for high variance and observed IQR is below 1.5 times the XMC2015 reference width | `transfer` · `narrow` |
| Other high-variance adjustment with no rank contrast and a span from the 3rd to the 22nd score below half the full range | `transfer` · `outer` |
| Other cases, including final variance damping or concentration near the extremes | `damping` · `keep` |

The midrange is the mean of the minimum and maximum. The `outward` check tests `(damping estimate − transfer estimate) × (midrange − sample mean) > 0`. The sign alone cannot establish that the estimate moved closer to the midrange. Once variance adjustment occurs, the first reversal rule no longer applies, even if the center was recomputed earlier. Stops at 36 or 48, the 101-boot reference and inputs without a schedule retain previous behavior.

## Preservation of earlier improvements

The table counts **conditions worse than `transfer` on the same assignments in each run**. New assignments can change which `damping` cases lose, so the original 97 and a new seed’s loss list are distinct.

| Run | Set | RMSE losses, damping → selector | Rate losses, damping → selector |
|---|---|---:|---:|
| [Development](../../results/selector/main.csv) | 340 synthetic | 110 → 18 | 14 → 5 |
| Development | 208 RF | 97 → 5 | 5 → 0 |
| [New main run](../../results/selector/validation.csv) | 340 synthetic | 90 → 11 | 20 → 8 |
| New main run | 208 RF | 80 → 4 | 12 → 2 |
| [Separate 100,000 trials each](../../results/selector/rfaudit.csv) | 208 RF | 80 → 12 | 13 → 3 |
| Separate 100,000 trials each | Original fixed 97 RF | 76 → 9 | 13 → 3 |

- On the 340 development transformations, the selector resolved 94 of 110 RMSE losses and retained 16. Expanding the upper tail of XMC2016 chip means produced two new losses at targets 0.3 and 0.5 pp. Nine of 14 rate losses disappeared and none appeared.
- The five remaining RF development losses were all four targets for m4_a lower expansion and target 0.4 pp for SD × 0.5. At lower expansion and target 0.2 pp, 33 smaller adjustments after variance handling contributed +0.00000111 pp². At SD × 0.5, only two of 50,000 trials changed after handling concentration at the extremes.
- In the 100,000-trial RF run on the fixed 97, **direct comparison with `damping`** gave 96 RMSE wins and one tie. Exceedance had 21 wins, 75 ties and one loss, an extra event on m2_a `heavy` at 0.2 pp. Across all RF conditions both metrics improved in 37 and worsened in 16.
- All 12 remaining RMSE losses against `transfer` in that RF run involved m4_a, with lower expansion or SD × 0.5 or 0.75 repeated at four targets each. The maximum gap was 0.000000749 pp. Each of the three rate losses was by one event. All 12 MSE and three rate differences were within 1.96 paired standard errors.
- All four RF configurations reduced mean RMSE versus `damping`. Exceedances rose by 10 on m2_a and fell by 20, 67 and 18 on m2_b, m4_a and m4_b. The candidates agreed 17,591,523 times. When they differed, the selector chose `transfer` 471,556 times and `damping` 2,736,921 times.

### Averages and tracked conditions

Arrows show `damping → selector` with equal weights for each target-specific condition. Exceedance means absolute error strictly above target.

| Set | Mean RMSE (pp) | Mean exceedance |
|---|---:|---:|
| 340 development transformations | 0.09828767 → 0.09827510 | 2.576182% → 2.575647% |
| 97 development RF | 0.07324356 → 0.07322218 | 0.171567% → 0.171052% |
| 340 new assignments | 0.09851997 → 0.09850602 | 2.616676% → 2.616382% |
| 292 new assignments excluding XMC2016 | 0.08976104 → 0.08974616 | 1.965908% → 1.965565% |
| 32 originals, new assignments | 0.10665017 → 0.10663784 | 2.999375% → 2.999844% |
| [156 new asymmetric](../../results/selector/skewcheck.csv) | 0.10384887 → 0.10383575 | 3.094744% → 3.094071% |
| [52 new P6](../../results/selector/p6audit.csv) | 0.04857240 → 0.04857131 | 0.077258% → 0.077135% |
| [144 earlier additional distributions](../../results/selector/peaks.csv) | 0.12761021 → 0.12761366 | 5.453889% → 5.453889% |

On the main run, RMSE beat [midpoint](guard.md) across all 340 transformations, the earlier `focus29`, the previous `union29` and 156 asymmetric conditions. Rate losses numbered 3, 0, 0 and 4 respectively. Against [early](early.md) on the main 340, RMSE losses stayed at 5 and rate losses fell from 6 to 5. Both averages retained their advantage over `transfer` in the 292 excluding XMC2016 and the 52 P6 cases.

**Some gains did not persist.** Against `damping` on the main 340, 75 conditions had higher RMSE and 13 higher rates. On the new 340, RMSE still beat midpoint throughout, but rate losses to midpoint increased from 6 to 7 on that seed. One extra event in `focus29` on m2_a lower expansion at 0.2 pp raised the rate from 0.800% to 0.805%. Mean exceedance on the new originals and mean RMSE on the earlier additional distributions also rose slightly.

Across the 52 development P6 cases, the mean rate rose from 0.076923% for `damping` to 0.077115%. Both averages improved on the separate new P6 run. For 500,000 trials at twice the SD and target 0.2 pp, RMSE fell 0.0946352 → 0.0946127 pp and the rate 3.3774% → 3.3718%, removing a net 28 events. Still, 32 of the new 52 P6 conditions had higher RMSE than `transfer`.

## Validation and uncertainty

We fixed the rule and evaluation plan at [61903c5](https://github.com/Kowntaewook/sram-puf-cli/commit/61903c5a3ae538c6d32a65294afd1b95d82f933c). Existing `main`, `stress` and `p6` data informed candidate choice before evaluation on new seeds. For 4,708 previous combinations we verified assignment seeds, stopping counts and both metrics for midpoint, early, transfer and damping within 10⁻¹². Adding 788 combinations brought the total to 140.08 million trials in 5,496 condition–seed combinations. Targets reuse assignments.

| New run | Seed | Trials per condition |
|---|---:|---:|
| validation | 20270109 | 20,000 |
| skewcheck | 20270110 | 20,000 |
| p6audit | 20270111 | 100,000 or 500,000 for doubled SD |
| rfaudit | 20270112 | 100,000 |

For three runs with equal trial counts we divided trial numbers into [20 blocks](../../results/selector/blocks.csv) and left out the same block across conditions in turn. Jackknife standard errors of mean differences therefore account for dependence from shared random assignments. Both columns give `selector − damping` means and Monte Carlo standard errors in pp.

| New run | RMSE difference ± SE | Rate difference ± SE |
|---|---:|---:|
| 208 RF, separate 100,000 each | −0.00001957 ± 0.00000035 | −0.0004567 ± 0.0000865 |
| Fixed 97 RF subset | −0.00002265 ± 0.00000037 | −0.0007010 ± 0.0000825 |
| 340 synthetic | −0.00001396 ± 0.00000070 | −0.0002941 ± 0.0001848 |

Both averages moved in the same direction across nine seeds for the main 340. The new 340’s rate difference was about 1.6 SEs, leaving uncertainty about a reduction from that run alone. The 1.96 multiplier gauges the size of differences without simultaneous testing across conditions. These SEs cover **reassignment of the same chips** only. Reproduction on a separate manufacturing lot or new device family remains untested.

## Reproduction

```sh
python3 src/selector.py --view changes --against transfer
python3 src/selector.py --view rf97 --target-rmse 0.2
python3 src/selector.py --sample rfaudit --view controls
python3 src/selector.py --sample rfaudit --view uncertainty --against damping
python3 src/selector.py --sample validation --view losses --against damping --format csv
python3 src/selector.py --sample p6audit --view sd2
python3 src/selector.py --scores examples/selector_scores.json --reference 9 --order 1 2 3 4 5 6 7 8 9
```

The last command uses 24 synthetic scores. Adjustments are +0.0018984 pp for `transfer` and +0.0031200 pp for `damping`. The `outward` condition selects the former and gives about 7.910185%. For real data, supply the nine-position order recorded when repeating the balanced 12-board schedule. Omit `--order` without that record.

- `--view losses` lists conditions with either metric higher than the specified comparator. `--view new-loss` lists cases where `damping` had no loss on the same seed and selection introduced one. The default comparator is `transfer`. `--view changes` counts ties as resolved losses.
- The [condition table](../../results/selector/main.csv) uses comparator minus selector in `*_gain_pp2` and `*_gain_pp`, so positive means improvement. The [uncertainty table](../../results/selector/uncertainty.csv) uses selector minus comparator in `*_delta_pp`, so negative means improvement.
- Replay with `python3 src/selector_study.py` using the Python standard library and seven worker processes. Check stored results with `python3 -m unittest discover -s tests -p 'test_selector.py'`.
