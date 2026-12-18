# Automatic selection between two XMC estimators

[Reports](README.md) · [Korean](../ko/switch48.md) · [Plan](validation/SWITCH48_PLAN.md) · [Complete fits](../../results/switch48/summary.csv) · [Missing windows](../../results/switch48/omissions.csv) · [Previous study](resilient48.md)

**Both absolute bias and RMSE fell in 46 of the 56 historical losses** relative to the latest regularized correction. Within the 56, mean absolute bias fell 5.26% and mean RMSE fell 1.71%. Compared with the earlier blend, both errors fell in 21 and rose in 29. The switch beat both controls on both averages across all 176 cells and across the 1,760 missing-window cells. It preserved the 48-board cap, measurement costs and regularized interval widths.

## Why both errors increased in 56 cells

We fixed the 56 cells where the **regularized** correction had higher absolute bias and RMSE than **blend_transfer** in the [previous pooled results](../../results/resilient48/diagnosis.csv). Each of four targets contributed 14 cells. There were 32 on XMC2015 and 24 on XMC2016. Both errors rose in each stream in 55 cells. Paired bounds with multiplicity adjustments supported increases in both absolute bias and MSE in 54. The uncertain contrasts were bias for XMC2016 window 08 at 0.4 pp and 36 boards, and MSE for window 11 at 0.5 pp and 48 boards.

In the [cell breakdown](../../results/switch48/historical.csv) mean absolute bias rose from 0.029841 to 0.033429 pp and mean RMSE from 0.061443 to 0.063086 pp. Squared bias contributed 0.010161 pp² **(86.4%)** of the summed 0.011765 pp² increase in MSE. Variance contributed 0.001604 pp². In 13 cells, higher squared bias outweighed lower variance. Bias changed sign in six.

- **XMC2015** underestimated in all 32. Window 04 contributed 14 cells, with mean signed bias moving from −0.047006 to −0.047704 pp. The larger shifts in windows 07 and 10 were −0.00573 and −0.00624 pp.
- **XMC2016** underestimated in the eight cells of windows 06 and 07 and overestimated in the other 16. Together, XMC2015 windows 07 and 10 and XMC2016 windows 06 and 07 accounted for 64.6% of the total increase in MSE across 16 cells.
- The [previous development data](../../results/resilient48/ablation.csv) separate the shifts by term. In XMC2015 window 07 the location terms contributed −0.073818 pp, skew −0.008846, tail features +0.042180 and bounded deviations +0.034749, giving −0.005735 pp. In XMC2016 window 11 the tail contribution reached +0.106812 pp and the net shift was +0.008195 pp. Each shift reinforced an existing bias. This decomposition identifies an estimator effect. It cannot establish a physical cause in the chips.

## How the switch works

The [rule frozen before replay](https://github.com/Kowntaewook/sram-puf-cli/commit/3378a148c2b612d385a93b56c0cadc6ee8b21a18) selects one center per allocation. Both [candidates](../../src/resilient48.json) use the designated source year, with the corresponding deletion fits if a training window is missing. The two-panel shared estimator stays unchanged.

1. Calculate both centers and the regularized half width h from the existing reservation of nine starts per board. Let d be the blend center minus the regularized center.
2. The [direction score](../../src/switch48_method.py) is `7.75 − 400x[12] + x[6] + 2x[61] + 3(x[22] − x[74])` with zero-based indexing. x[12] is the median across boards of within-board standard deviations over triples. x[6] compares between-board spread with within-board triple variance. x[61] is the standardized third moment of pair scores. x[22] averages the median minus mean triple score across boards. x[74] averages the median pair residual after removing individual start effects.
3. Require the score to agree in sign with d and exceed 0.30 in magnitude. Select the blend only if |d| ≤ 0.20h and its skew coefficient is within 0.08 of −0.20. Otherwise retain the regularized correction. Both choices have full width 2h.

The per-draw decision has no input for evaluation year, window identity, true frame mean or loss membership. During design we screened features, weights and cutoffs using historical errors and deletion results on both years. Skew in particular can distinguish the panels. This is an internal check using new assignments on the same XMC4500 boards.

## Matched comparisons

Arrows run from regularized to switch. Errors and full widths are in percentage points (pp). The last two columns count joint decreases and increases relative to regularized and blend respectively. The full rows use the complete training year. The drop rows pool ten single-window omissions. Years identify evaluation panels.

| Fit | Group | Mean absolute bias | Mean RMSE | Blend use | Both lower / higher | Both vs blend, lower / higher |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| full | total | 0.023499 → 0.022557 | 0.057998 → 0.057516 | 25.34% | 91 / 38 | 122 / 30 |
| full | loss56 | 0.033487 → 0.031725 | 0.063108 → 0.062031 | 30.47% | 46 / 9 | 21 / 29 |
| full | other120 | 0.018837 → 0.018279 | 0.055613 → 0.055408 | 22.95% | 45 / 29 | 101 / 1 |
| full | XMC2015 | 0.028737 → 0.028176 | 0.060682 → 0.060106 | 25.93% | 48 / 21 | 69 / 14 |
| full | XMC2016 | 0.018260 → 0.016938 | 0.055313 → 0.054925 | 24.75% | 43 / 17 | 53 / 16 |
| full | transfer11 | 0.050817 → 0.050392 | 0.074366 → 0.074087 | 17.15% | 7 / 3 | 11 / 0 |
| full | transfer28 | 0.040420 → 0.040017 | 0.067251 → 0.067022 | 28.71% | 14 / 13 | 20 / 8 |
| full | prior22 | 0.026552 → 0.024327 | 0.061378 → 0.060638 | 35.40% | 16 / 5 | 6 / 11 |
| full | core128 | 0.025226 → 0.024323 | 0.059274 → 0.058816 | 25.91% | 72 / 29 | 81 / 30 |
| full | rare | 0.021344 → 0.020470 | 0.063401 → 0.063004 | 21.33% | 5 / 1 | 5 / 0 |
| drop | total | 0.024090 → 0.023293 | 0.058297 → 0.057844 | 21.53% | 868 / 296 | 1206 / 356 |
| drop | loss56 | 0.033444 → 0.031592 | 0.063233 → 0.062129 | 26.57% | 401 / 64 | 214 / 271 |
| drop | other120 | 0.019724 → 0.019420 | 0.055993 → 0.055845 | 19.18% | 467 / 232 | 992 / 85 |
| drop | XMC2015 | 0.028907 → 0.028165 | 0.060906 → 0.060260 | 26.50% | 556 / 175 | 559 / 217 |
| drop | XMC2016 | 0.019272 → 0.018421 | 0.055687 → 0.055428 | 16.56% | 312 / 121 | 647 / 139 |
| drop | core128 | 0.025775 → 0.024950 | 0.059563 → 0.059118 | 21.95% | 650 / 236 | 820 / 310 |

- **Historical 56.** Both streams gave 46 joint improvements, nine joint increases and one mixed outcome. Pooled paired intervals supported all 46 decreases and nine increases. Both errors fell for all 32 XMC2015 cells and 14 of 24 XMC2016 cells. Within this group the blend averaged 0.029876 pp absolute bias and 0.061455 pp RMSE. The switch remained 6.19% and 0.94% higher.
- **Remaining losses.** Switching shifted signed bias from −0.037767 to −0.039791 pp in XMC2016 window 06 and from −0.064718 to −0.066326 pp in window 07. Underestimation grew for all eight targets across these windows. In window 08 both errors rose at 0.3 pp and 48 boards, while only absolute bias fell at 0.4 pp and 36 boards. Among the other 120 cells, 29 had new joint increases. Seventeen were in XMC2015 window 11, with mean positive bias rising from 0.024016 to 0.024484 pp.
- **All 176.** Mean absolute bias and mean RMSE fell by 4.01% and 0.83% against regularized and by 9.97% and 2.01% against blend. Compared with regularized, absolute bias fell in 115 cells and RMSE in 114. All 11 transfer11 improvements over blend remained. [Complete results](../../results/switch48/complete.csv)
- **All 1,760 deletions.** Mean absolute bias and RMSE fell by 3.31% and 0.78% against regularized and 29.53% and 9.72% against blend. Averaging over the 88 opposite-year cells for each source and omission, both errors fell for 17 combinations and tied for three against regularized. Both fell in all 20 against blend. The [individual results](../../results/switch48/deletion.csv) against regularized give 868 joint decreases, 296 joint increases, 264 ties and 332 mixed outcomes.

**Monte Carlo uncertainty.** Within the 56, we subtracted switch absolute bias from each control's absolute bias and averaged the lower and upper endpoints of the simultaneous cell intervals separately. The resulting bounds on mean gain were +0.001739 to +0.001784 pp against regularized and −0.001945 to −0.001752 pp against blend. The 56 were selected for historical blend superiority. Their comparison serves a different purpose from the full 176-cell comparison.

## Coverage and safeguards

| Fit | Method | Mean width | Mean coverage | Minimum | Lowest bound | Observed ≥95% |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| full | blend_transfer | 0.340742 | 99.324% | 95.571% | 95.506% | 176 / 176 |
| full | regularized | 0.331031 | 99.283% | 97.153% | 97.100% | 176 / 176 |
| full | switch | 0.331031 | 99.311% | 97.080% | 97.027% | 176 / 176 |
| full | unguarded | 0.331031 | 99.310% | 97.084% | 97.031% | 176 / 176 |
| full | neutral_skew | 0.331031 | 99.290% | 97.250% | 97.198% | 176 / 176 |
| drop | blend_transfer | 0.335367 | 97.642% | 45.381% | 45.198% | 1604 / 1760 |
| drop | regularized | 0.331031 | 99.259% | 95.687% | 95.612% | 1760 / 1760 |
| drop | switch | 0.331031 | 99.294% | 95.841% | 95.767% | 1760 / 1760 |
| drop | unguarded | 0.331031 | 99.108% | 80.505% | 80.359% | 1738 / 1760 |
| drop | neutral_skew | 0.331031 | 99.270% | 95.851% | 95.777% | 1760 / 1760 |

**Minimum coverage** with complete training was 97.080% in XMC2016 window 07, all stops at 0.5 pp. With window 04 removed from XMC2016, the minimum reached 95.841% on XMC2015 window 02, all stops at 0.2 pp (1,150,092 / 1,200,000). Stream minima were 97.0945% and 97.0655% for complete training and 95.8522% and 95.8298% for deletions. There were no invalid intervals. Mean coverage still exceeded 99% in both studies.

**Unguarded** switches on the direction score alone. It achieved slightly smaller complete-fit errors of 0.022499 pp mean absolute bias and 0.057509 pp mean RMSE. With missing windows, 22 cells missed 95% coverage and the minimum fell to 80.505%. All misses came from deleting windows 04, 11 and 02 from XMC2015, with 12, eight and two misses respectively. The blend skew coefficient moved too far from −0.20 to allow switching in these three fits. Removing both safeguards together cannot establish their separate effects. Using the blend alone at regularized widths also left 118 deletion cells below 95%.

**Neutral_skew** sets the third moment to 0.4 in the direction score only. Joint improvements in the 56 fell from 46 to 38. Overall complete-fit mean absolute bias and RMSE rose to 0.023083 and 0.057871 pp. This checks the contribution of skew to the direction score. The candidates, width and safeguard still use skew information.

## Overfitting and measurement costs

For each deletion the [gap](../../results/switch48/sensitivity.csv) is the absolute difference between the mean error across the [52 or 60 retained training keys](../../results/switch48/training.csv) and across the 64 opposite-year keys. We average gaps across omissions. The final two columns show the largest evaluation means over omissions. The both rows combine the two source years.

| Source | Method | Bias gap | RMSE gap | Worst mean absolute bias | Worst mean RMSE |
| --- | --- | ---: | ---: | ---: | ---: |
| both | blend_transfer | 0.014877 | 0.009919 | 0.091455 | 0.110581 |
| both | regularized | 0.008116 | 0.005551 | 0.031433 | 0.062715 |
| both | switch | 0.007889 | 0.005200 | 0.029812 | 0.061813 |
| XMC2015 | blend_transfer | 0.019025 | 0.012690 | 0.091455 | 0.110581 |
| XMC2015 | regularized | 0.006066 | 0.003937 | 0.026492 | 0.058753 |
| XMC2015 | switch | 0.006143 | 0.003739 | 0.026492 | 0.058753 |
| XMC2016 | blend_transfer | 0.010729 | 0.007149 | 0.034583 | 0.064084 |
| XMC2016 | regularized | 0.010167 | 0.007165 | 0.031433 | 0.062715 |
| XMC2016 | switch | 0.009636 | 0.006660 | 0.029812 | 0.061813 |

Both gaps and worst mean errors decreased relative to regularized across the two directions. The bias gap for training on XMC2015 increased slightly from 0.006066 to 0.006143 pp. The results do not establish uniform reductions in overfitting or coverage on a future production lot.

The [cost check](../../results/switch48/budget.csv) used 180,000 allocations per panel. All 288 batch, window and target combinations matched the existing measurement costs and read counts. The maximum was 48 boards, with means of 32.42 and 33.17 for XMC2015 and XMC2016. Relative to fixed46 the existing plan cut XMC2015 cycles from 3,236.17 to 2,251.71 (30.42%) and modeled XMC2016 cost from KRW 1,906,331 to KRW 1,362,608 (28.52%). Switching required no extra measurements.

## Evaluation units and reproduction

The target is the frame mean bit disagreement over 36 pairs of nine consecutive starts for that year and window. On each matched allocation we subtract the target from each estimate. We compute the absolute mean error and root mean square error within each cell and average with equal cell weights. The core128 check excludes the overlapping all and early aggregates. Deletion fits reuse each allocation.

- Each of two streams uses six batches of 100,000 draws per panel for the primary windows and another six for the additional windows. Only the six exact 0.5 pp / 48-board stops use [separately sampled](../../results/switch48/proposals.csv) conditional allocations, 90,000 per cell per stream. The all and early aggregates and the cost comparison retain the ordinary assignment frequencies.
- One-sided Wilson lower bounds use Bonferroni correction within each method over 176 complete or 1,760 deletion cells. The [complete paired comparisons](../../results/switch48/diagnosis.csv) use normal approximations corrected separately for 352 signed bias sums and differences and 176 MSE differences per control. They quantify Monte Carlo uncertainty for these fixed panels.
- In the summary tables, `both` and `both_worse` count cells with both errors lower or both higher than regularized. The fields `vs_blend_both` and `vs_blend_worse` compare against the blend. The field `blend_pct` averages the fraction choosing blend within each cell.

The [CLI](../../src/switch48.py) uses the Python 3.11+ standard library. For recorded data, specify the training year chosen before measurement with `--source` and any missing source window with `--omit`. Read the selected estimator from `chosen`. The example illustrates the input format.

```sh
python3 src/switch48.py --group total
python3 src/switch48.py --group loss56
python3 src/switch48.py --view historical --format csv
python3 src/switch48.py --view diagnosis --group loss56 --reference regularized
python3 src/switch48.py --view diagnosis --group loss56 --reference blend_transfer --format json
python3 src/switch48.py --view complete --group rare --method switch
python3 src/switch48.py --view omissions --group total --omit any
python3 src/switch48.py --view omissions --source XMC2015 --method switch
python3 src/switch48.py --view deletion --source XMC2016 --omit block_04 --group transfer11 --method switch
python3 src/switch48.py --view sensitivity --method switch
python3 src/switch48.py --view budget
python3 src/switch48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/switch48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --source XMC2016
python3 src/switch48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --source XMC2015 --omit block_02
```

Full reproduction needs the [study dependencies](../../requirements.txt) and a C++17 compiler. Use a separate checkout because these commands rewrite the study tables. The [previous procedure](resilient48.md) verifies the fitted coefficients.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/switch48_study.py --workers 4
python3.12 -B src/switch48_report.py
python3.12 -B -m unittest discover -s tests -p test_switch48.py
```
