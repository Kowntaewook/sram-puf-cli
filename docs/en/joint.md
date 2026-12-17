# Can we reduce both RMSE and target exceedance after stopping early?

[Experiment reports](README.md) · [Korean edition](../ko/joint.md)

**Using the position schedule reduced RMSE against both midpoint and the previous method in all seven persistent and 22 new losses.** Against the previous method, exceedance fell in 16 conditions, tied in 12 and rose in one. Assignments and stopping sizes stayed fixed.

[Fixed 29 and final repeat](../../results/joint/focus29.csv) · [Causes by condition](../../results/joint/causes.csv) · [Summary](../../results/joint/summary.csv) · [Preceding study](rounds.md)

## Results on the fixed 29

Cells give **mean condition-level RMSE in percentage points (pp) / mean target exceedance rate in percent**. Conditions receive equal weight regardless of trial count. An exceedance occurs when absolute error strictly exceeds the target. Lower RMSE can coincide with higher exceedance.

| Conditions | Midpoint | Previous position rule | Final schedule rule |
|---|---:|---:|---:|
| 7 existing | 0.118258 / 2.211 | 0.122158 / 3.901 | **0.109937 / 1.940** |
| 22 new | 0.073558 / 0.875 | 0.073738 / 0.895 | **0.072865 / 0.846** |
| 29 fixed | 0.084348 / 1.197 | 0.085426 / 1.620 | **0.081814 / 1.110** |
| Same 29, seed 20261222 | 0.085008 / 1.236 | 0.085951 / 1.640 | **0.082278 / 1.126** |
| Same 29 after freezing revision, seed 20261224 | 0.084766 / 1.233 | 0.085579 / 1.617 | **0.082012 / 1.110** |

Against the previous method in the main run, mean RMSE fell **4.23%** and mean exceedance fell **0.510 pp**, a relative reduction of 31.48%. The raw mean yielded 0.096466 pp and 3.581%. The **scores-only method without a schedule** also improved both averages against the previous method, but its 0.083911 pp and 1.360% left exceedance higher than midpoint.

| Comparison on the 29 | Both lower | Lower RMSE, tied rate | Lower RMSE, higher rate |
|---|---:|---:|---:|
| Main vs previous | 16 | 12 | 1 |
| Main vs midpoint | 9 | 17 | 3 |
| Final additional seed vs previous | 16 | 12 | 1 |
| Final additional seed vs midpoint | 10 | 15 | 4 |

Of 18 conditions where midpoint had zero exceedances in the main run, 16 retained zero. The single condition with higher exceedance than the previous method varied by seed.

- In the main run on P6 at twice the SD and target 0.2 pp, the rate rose from 3.51% to 3.54%. The rule removed 39 exceedances and created 42 over 10,000 trials. The Monte Carlo standard error (MCSE) of the difference was 0.090 pp.
- With the final additional seed on RF m2_a at SD × 0.75 and target 0.2 pp, the rate rose from 0.066% to 0.090%. The net increase was 12 in 50,000 trials, with an MCSE of 0.0098 pp.

## Examples

| Condition and target (pp) | Midpoint | Previous | First candidate | Final |
|---|---:|---:|---:|---:|
| XMC2016, SD × 0.75, 0.2 | 0.116076 / 7.38 | 0.132045 / 14.94 | 0.100195 / 6.54 | 0.102222 / 6.96 |
| XMC2016, SD × 0.75, 0.3 | 0.131204 / 2.39 | 0.133306 / 6.83 | 0.101852 / 2.29 | 0.103676 / 2.29 |
| XMC2016, expanded upper tail, 0.5 | 0.201850 / 2.05 | 0.210480 / 1.85 | 0.182976 / 0.66 | 0.185737 / 0.66 |
| RF m4_a, SD × 2, 0.2 | 0.142590 / 16.31 | 0.143043 / 16.59 | 0.142875 / 16.52 | 0.140769 / 15.85 |

In the first row the final method removed 834 previous exceedances and added 36, lowering the rate by 7.98 pp. In the last it removed 161 and added 87, lowering the rate by 0.74 pp.

**The second revision had a cost.** On the new 22, the first candidate’s 0.8768% exceedance exceeded midpoint’s 0.8745%. The revision lowered it to 0.8464% and recovered two RMSE losses against midpoint. The first candidate had lower RMSE on three XMC2016 conditions and a lower mean across the fixed 29, 0.081676 versus 0.081814 pp. We selected the revision because both averages beat both comparators in each of the two subsets.

## Why seven losses persisted and 22 appeared

From the [previous reference table](../../results/round/main.csv) we fixed the 29 conditions where RMSE exceeded midpoint. The previous exceedance rate was higher in 15, tied in 12 and lower in 2. Within each condition and decision branch we summed previous squared error minus midpoint squared error and divided by the condition’s full trial count. The contributions sum to its MSE difference.

| Fixed set | Largest loss from skipping | Largest loss from position adjustment | Largest loss from moving toward median |
|---|---:|---:|---:|
| 7 existing | 3 | 3 | 1 |
| 22 new | 0 | 17 | 5 |

- **Underestimation after skipping dominated on XMC2016.** Three conditions accounted for 91.36% of total excess MSE against midpoint across the 29. At SD × 0.75 and target 0.2 pp, all 1,342 new exceedances were underestimates, including 1,337 at 24 boards. Subtracting 586 resolved events left 756 extra in 10,000. The 897 skips at 24 boards had mean error −0.2940 pp.
- **Unnecessary correction affected P6 and RF.** Midpoint kept the raw mean in all four doubled-SD P6 targets and all 22 new conditions. At target 0.4 pp for RF m2_a with an expanded lower tail, the previous position adjustment fired 128 times in 50,000 trials. Within those trials mean error rose from +0.0051 pp for midpoint to +0.1271 pp. The final rule reduced it to +0.0215 pp and resolved all four resulting exceedances.
- **Error direction varied by stopping size.** In RF m4_a at twice the SD and target 0.2 pp, the first candidate’s mean errors were −0.05073, +0.05296 and +0.08711 pp at 24, 36 and 48 boards. This observation informed the revision. Sample composition also varies with stopping size, so these differences cannot show that more measurements cause bias.

In the [branch and stopping-size table](../../results/joint/causes.csv), `old_created_low/high` counts low or high misses by the previous method where midpoint passed. `joint_saved/created` counts exceedances removed or added by the final method against the previous one.

## Changes to the adjustment

1. **Check the prespecified position.** Among XMC2015 triples excluding the first boot, those containing position 1 averaged 4.700776%, ahead of second-ranked position 8 at 4.214854%. Position 1 here is physical boot 2. With a saved assignment, allow the new position adjustment only if the boards sharing that position rank uniquely first in the [rank contrast](rounds.md) at stopping. Keep the strong upper-tail adjustment and the existing position correction for wide samples.
2. **Separate small and large moves.** For narrow samples with weak rank evidence, give limited weight to scores near both quartiles. At rank contrast ≥ 0.8 and low within-group spread, partially use a trimmed mean plus historical XMC2015 upper excess. Without a schedule, `scores` uses a smaller movement limit and stricter spread criterion. Both changes contribute to performance differences.
3. **Limit overcorrection.** When the range is below five historical IQRs, cap the extra move from the default estimate at 2–4 SEs depending on rank. Counts for `n_scheduled` and capped cases `n_capped` are separate.
4. **Reduce long-tail effects at later stops.** For 36 or 48 boards meeting the SE target without another tail adjustment and with central width below 2.5 times its historical value, partially use the trimmed mean if the longer median-to-end distance exceeds 2.5 sample IQRs and the two distances differ by more than half an IQR. The 101-boot reference retains the previous method.

We fixed the [first plan](validation/JOINT_PLAN.md) and [formula](../../src/joint_adjustment.py) before 18.8 million trials. After inspecting those results we fixed the [follow-up plan](validation/JOINT_REFINEMENT.md) and [revision](../../src/joint_refinement.py). The second run reuses earlier paths and verifies the [SHA-256 hashes of nine earlier files](../../validation/joint_first.sha256). The trial counts overlap.

## Performance beyond the fixed 29

The final run comprised 24.68 million trials across 1,768 conditions. The last two columns count **higher RMSE / higher exceedance** against midpoint and the previous method respectively. A condition can count in both.

| Data | Midpoint RMSE / rate | Previous RMSE / rate | Final RMSE / rate | Losses vs midpoint | Losses vs previous |
|---|---:|---:|---:|---:|---:|
| [32 original](../../results/joint/main.csv) | 0.134196 / 5.148 | 0.111503 / 3.573 | 0.109766 / 3.264 | 0 / 1 | 18 / 5 |
| [340 synthetic](../../results/joint/main.csv) | 0.111816 / 3.836 | 0.103062 / 3.024 | 0.101181 / 2.808 | 17 / 23 | 145 / 70 |
| [340 repeated](../../results/joint/repeat.csv) | 0.112431 / 3.873 | 0.103387 / 3.024 | 0.101532 / 2.819 | 16 / 19 | 142 / 65 |
| [Earlier 224](../../results/joint/extra.csv) | 0.100104 / 3.454 | 0.094240 / 2.965 | 0.091138 / 2.512 | 29 / 18 | 124 / 44 |
| [Earlier 168](../../results/joint/fresh.csv) | 0.109725 / 4.020 | 0.103499 / 3.507 | 0.100808 / 3.034 | 27 / 3 | 108 / 35 |
| [160 added after first freeze](../../results/joint/new.csv) | 0.100581 / 3.298 | 0.095138 / 2.772 | 0.092751 / 2.436 | 15 / 10 | 62 / 30 |
| [340 repeated after revision freeze](../../results/joint/confirm.csv) | 0.112640 / 3.936 | 0.103764 / 3.090 | 0.101906 / 2.879 | 20 / 19 | 147 / 67 |
| [100 added after revision freeze](../../results/joint/holdout.csv) | 0.098260 / 2.754 | 0.094603 / 2.477 | 0.092788 / 2.262 | 5 / 8 | 35 / 15 |

**On the 340 synthetic conditions, RMSE losses to midpoint fell from 29 to 17 and exceedance losses from 38 to 23.** The 17 new RMSE losses outside the old 29 comprised four light-tail RF m4_b targets, four P6 targets each for expanding the upper tail of chip means, reflection and expanding the full upper tail, and P6 at SD × 1.05 and target 0.4 pp. The largest RMSE deficit was 0.0004572 pp. The largest rate deficit was 1.25 pp on XMC2016 with lighter tails for chip means at target 0.5 pp.

- Both metrics beat the previous rule in 62 synthetic conditions and lost in 57. The first candidate’s overall 0.101089 pp and 2.799% were also slightly lower than the final values. Aggregate means alone provide weak grounds for replacing the earlier rule throughout.
- Among 23 earlier losses where only exceedance was higher than midpoint, the final rate beat the previous method in 16, tied in 6 and lost in 1. RMSE increased against the previous method in 14.
- With the additional seed after freezing the revision, all four P6 targets among the original 32 had higher RMSE than midpoint. For new transformations, [3 of 28 combinations](../../results/joint/holdout_audit.csv) violated the allowed range, leaving 25 combinations × four targets. See also [exclusions for the earlier 160](../../results/joint/audit.csv).

### Interpretation

For each paired difference in squared error, divide the sample SD by the square root of the trial count to obtain the MCSE of the mean. For exceedance, score each trial +1 for a resolved event, −1 for a new event and 0 otherwise, then scale the mean and MCSE by 100. `gain` means comparator minus final, with positive values favoring the final rule. The RMSE tie tolerance is 10⁻¹² pp.

With the final extra seed, all 29 beat midpoint on RMSE, but only 24 paired MSE differences exceeded 1.96 MCSEs. This threshold describes simulation variability. Zero observed exceedances cannot establish zero risk. Transformations and targets share chips and assignments, and observed results informed rule changes. New seeds and transformations assess reproducibility on these chips. Generalization needs new independent data.

## CLI reproduction

Run from the repository root. Supply the actual positions assigned to design positions 1–9 in order with `--order`. Repeat the [balanced 12-board sequence](../../src/boot.py). The example uses 24 observed scores from path 13 of XMC2016 with seed 20261216, the first to trigger the new position adjustment. Design position 8 received actual position 1. **Use the assignment for your own data.** Omit `--order` when unknown.

```sh
python3 src/joint.py --scores examples/joint_scores.json --reference 9 --order 3 4 5 7 2 6 8 1 9
python3 src/joint.py --scores examples/joint_scores.json --reference 9 --format json
python3 src/joint.py --view focus29
python3 src/joint.py --view prior7 --sample confirm
python3 src/joint.py --view new22 --sample confirm --format csv
python3 src/joint.py --view causes --target-rmse 0.2
python3 src/joint.py --view losses --sample holdout
python3 src/joint_study.py
python3 -m unittest discover -s tests
```

`--view losses` shows rows with higher RMSE or exceedance than midpoint. `--view exceed23` selects the fixed 23 previous rate losses without an RMSE loss. CSV and JSON via `--format csv` or `--format json` include raw, first candidate, revision and paired error measures. `joint_study.py` recalculates all tables.
