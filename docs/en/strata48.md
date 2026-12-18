# Coverage by stopping count and maximum RMSE gaps

[Reports](README.md) · [Korean](../ko/strata48.md) · [XMC plan](validation/STRATA48_PLAN.md) · [External plan](validation/STRATA48_EXTERNAL.md) · [Previous comparison](residual48.md) · [Tables](../../results/strata48/)

## XMC results

**Both errors fell in all four XMC2016 regressions and all four earlier XMC2015 regressions.** Across 176 complete cells the mean absolute bias fell 8.40% and mean RMSE fell 3.03%. We compare the previous refined rule with the [new correction](../../src/strata48_method.py) on identical assignments, using percentage points throughout. Absolute bias is the absolute value of the mean signed error in each cell. RMSE is computed within each cell. We then average cells equally. Groups overlap.

| Evaluation | Cells | Mean absolute bias | Mean RMSE | Both lower / higher | Minimum coverage |
| --- | ---: | ---: | ---: | ---: | ---: |
| XMC2016 02 | 4 | 0.022250 → 0.002935 | 0.052030 → 0.045954 | 4 / 0 | 99.650% |
| XMC2015 02 | 4 | 0.071729 → 0.052567 | 0.087427 → 0.070559 | 4 / 0 | 99.743% |
| prior119 | 119 | 0.020812 → 0.019763 | 0.055666 → 0.053950 | 70 / 11 | 98.134% |
| complete | 176 | 0.018083 → 0.016565 | 0.054135 → 0.052493 | 109 / 11 | 98.134% |
| deletion | 1,760 | 0.018812 → 0.017425 | 0.054433 → 0.052847 | 1,089 / 152 | 97.749% |
| supplement | 1,872 | 0.027385 → 0.024866 | 0.061013 → 0.057973 | 1,067 / 131 | 97.356% |
| block_01 | 8 | 0.032707 → 0.032708 | 0.066565 → 0.066564 | 3 / 0 | 99.578% |

The [detailed differences](../../results/strata48/diagnosis.csv) show 11 new joint regressions in XMC2015 window 11. Of their summed MSE increase, 96.82% came from higher variance and the remainder from higher squared bias. The paired bounds in the table exclude zero in the same direction for both absolute bias and MSE in 106 of the 109 joint improvements, including the four XMC2016 cells, and all 11 joint regressions. Among the previous 119 wins, 112 still beat the older protected reference on both metrics and none lost to it on both. In the 40 deletion variants of window 02 the two errors fell together in 36 cases for XMC2016 and all 40 for XMC2015. The remaining four XMC2016 variants deteriorated on both. The initial window's mean bias rose slightly.

**Why window 02 regressed.** In the [previous four losses](../../results/strata48/historical.csv), the adjustment changed the average signed bias from +0.002534 to −0.022260. Summed squared bias rose 0.001955 pp² while variance fell 0.001585 pp². The downward adjustment overshot near-zero bias. Under some source refits it still helped. We retained the shared fallback and replaced the 53 weights. The displacement cap changed from 25% to 35% of the unchanged half width. The [fit](../../src/strata48_fit.py) uses 2,800 historical pilot positions per cell, with reuse for sparse groups. It penalizes joint losses and both average and peak gaps. The four regressions informed the objective. No window identifier or reference mean enters a live prediction.

**Why the maximum gap grew.** In the [previous refits](../../results/strata48/historical_gap.csv) the worst XMC2015 omission moved from 08 to 11. Dropping 11 reduced training RMSE by 0.002378 but evaluation RMSE by 0.003830. The lower evaluation value moved further away. For XMC2016, omitting 10 reduced training RMSE by 0.003079 and evaluation RMSE by 0.003014. This increased the gap by 0.000065.

| Training source | Mean bias gap | Mean RMSE gap | Maximum RMSE gap | Worst evaluation RMSE |
| --- | ---: | ---: | ---: | ---: |
| XMC2015 | 0.004624 → 0.003000 | 0.003668 → 0.003575 | 0.006192 → 0.004863 | 0.054704 → 0.052458 |
| XMC2016 | 0.007966 → 0.005648 | 0.006271 → 0.005698 | 0.008253 → 0.007626 | 0.057893 → 0.056025 |

For each source we take the absolute difference between the retained training mean and the 64 opposite-year core cells, then average or maximize over ten omissions. The new [maximum gaps](../../results/strata48/gaps.csv) fell 21.46% and 7.59%. The two underlying candidates were refit. The shared correction used both panels during development and stayed fixed. This is a sensitivity analysis of missing windows.

The [frozen replay](https://github.com/Kowntaewook/sram-puf-cli/commit/a2a1b7a797c7130b3782ffe50937597973de02d4) includes 888 exact cells per stop. All 2,664 reached 95% observed coverage, with minima of 97.356%, 97.581% and 97.433% for 24, 36 and 48. The minimum one-sided Wilson lower bound after correction within each family was 97.038%. The previous rule missed one cell at 94.897% on XMC2015 window 02, target 0.5, stop 48, excluding 04. The 1,872 added cells cover seven more windows with complete and incomplete training plus the initial window with full training.

[Costs](../../results/strata48/budget.csv) were identical on paired allocations. Compared with fixed46, power cycles on XMC2015 fell from 3,236.54 to 2,255.02 (30.33%). Modeled XMC2016 cost fell from KRW 1,906,230 to 1,361,754 (28.56%). Each panel had 180,000 cost checks. Mean device counts were 32.48 and 33.15 with a maximum of 48. Mean complete-cell width stayed at 0.331024 pp.

## External chips and early stopping

We reused [AuthentiMem](https://sourceforge.net/projects/authentimem/files/) from [Talukder, Ferdaus and Rahman](https://doi.org/10.1145/3597024). Each reference is the 345-chip mean of all 36 pair mismatch rates in columns 2–10 or 11–19. Both windows use the same chips. Both influenced this study. All three comparisons use new assignments on known hardware.

**Why 75.18% occurred.** In the previous first window at target 0.4 pp, only 1,030 of 1,370 intervals covered when stopping at 24. A stop at 24 selects three-reading scores with standard deviation at most 0.4√24 ≈ 1.96 pp. This selected samples with low mean scores and small between-chip dispersion. Mean signed error was −0.4452 pp and width 2.0110 pp. At 48 these were +0.0264 and 2.9770. The same selection that led to an early stop narrowed the interval. In the new [base replay](../../results/strata48/external.csv) the reference covered 9,026 of 12,000 matched conditional draws. In 2,715 of 2,974 misses the interval lay below the truth.

### What the CLI estimates

- **blocks** needs only the original inputs. Permute the observed blocks of 12 triple scores, keep orders with the same stopping decision, and add the change in the average reserved triple score to the original full-record mean. At 24 or whenever the reservation covers the stop, this adjustment is zero.
- **inventory** also uses manufacturer totals for the frame and the labels of reserved chips. For each reserved chip, estimate manufacturer means from the other reserved chips with a half-observation of shrinkage toward their mean. Add the average difference between the predictions for the unsampled frame and the omitted chip, scaled by the unsampled fraction. Include half the block adjustment. Conditional on the other reserved chips, the omitted chip is uniformly sampled from the remaining frame. This explains the zero-mean inventory adjustment over all ordinary assignments. Conditioning on the stop can change its mean.
- **Point and interval**. The CLI returns the overall estimator as `verification_pct`. The interval midpoint, `conditional_center_pct`, adds a shift to address low estimates at early stops. Rows ending in `_stop` score that midpoint. Their intervals are identical to the corresponding overall estimator. The working shift is `0.375 × min(1,k/n)² × max(0,2.85 − t√k)` before 48 and zero at 48, where t is the target in pp, k the stopping count and n the reserved count. The [formula](../../src/strata48_external.py) partially stabilizes the observed SD and adds a penalty for very low stopping thresholds. Its constants were explored on these data. No general coverage guarantee follows.

### Width and coverage

1. The [first comparison](https://github.com/Kowntaewook/sram-puf-cli/commit/7699ea115f73e5e853cd187b8035c958f0b7d472) cleared 24/24 for both methods. Without labels, blocks reached a minimum of 97.62%. Width fell 18.86% under ordinary assignment but rose 36.58% with equal weight per stop cell. With inventory the minimum was 97.97%. Ordinary width fell 31.52% but equal-cell width rose 11.19%.
2. The [constant reduction](https://github.com/Kowntaewook/sram-puf-cli/commit/2c3760c27984be277dd6859eb5e1531901d4cd96) multiplied early widths by 0.875 and final widths by 0.925. It [failed](../../results/strata48/tight_external.csv) on columns 11–19 at 0.2 pp and 36 chips, covering 11,371 of 12,000 draws (94.76%). We retain this comparison for diagnosis.
3. The [adaptive follow-up](https://github.com/Kowntaewook/sram-puf-cli/commit/b23b361b4b974cd8f898d550d0666cdd1af70e38) uses a factor of 0.90 at 48 and `0.80 + 0.18 × clip((2.85 − t√k)/1.6, 0, 1) × min(1,k/n)³` earlier. This reduces shrinkage when a low threshold selects a homogeneous sample and the decision uses most or all reserved chips. Both follow-ups were exploratory. Each used a new pair of streams after freezing its formula.

The [adaptive comparison](../../results/strata48/adaptive_external_summary.csv) gives equal weight to eight window and target combinations in `ordinary`, using their natural stopping frequencies. The `stops` group weights all 24 exact cells equally. The last three groups break down those 24 cells by stop. The first three metrics are means in pp. Bounds are one-sided Wilson lower limits with Bonferroni adjustment within each method's family of 24 or eight. They quantify sampling uncertainty within the simulation. Selection of methods on the same panel adds uncertainty beyond those bounds.

| Group | Method | Absolute bias | RMSE | Width | Min coverage | Min lower bound | ≥95% |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ordinary | external_mean | 0.000650 | 0.524384 | 2.673798 | 98.144% | 98.068% | 8/8 |
| ordinary | adaptive | 0.000624 | 0.342249 | 1.615282 | 97.138% | 97.044% | 8/8 |
| ordinary | adaptive_stop | 0.010940 | 0.338434 | 1.615282 | 97.138% | 97.044% | 8/8 |
| stops | external_mean | 0.275596 | 0.684799 | 2.237457 | 20.333% | 19.301% | 12/24 |
| stops | adaptive | 0.222424 | 0.499388 | 2.216829 | 96.408% | 95.889% | 24/24 |
| stops | adaptive_stop | 0.054696 | 0.434506 | 2.216829 | 96.408% | 95.889% | 24/24 |
| 24 | external_mean | 0.390147 | 0.778747 | 1.939854 | 56.267% | 54.965% | 0/8 |
| 24 | adaptive | 0.297628 | 0.562654 | 2.427916 | 96.408% | 95.889% | 8/8 |
| 36 | external_mean | 0.385200 | 0.744512 | 1.994727 | 20.333% | 19.301% | 4/8 |
| 36 | adaptive | 0.323496 | 0.590113 | 2.598047 | 97.414% | 97.250% | 8/8 |
| 48 | external_mean | 0.051443 | 0.531137 | 2.777791 | 98.317% | 98.232% | 8/8 |
| 48 | adaptive | 0.046146 | 0.345398 | 1.624525 | 96.831% | 96.652% | 8/8 |

**Matched comparison.** With equal weight per stop cell, the overall estimator reduced mean absolute bias by 19.29% and RMSE by 27.08%. RMSE fell in all 24 cells. Absolute bias fell in 22 and rose in both 0.2 pp cells at 48. The shifted midpoint reduced conditional mean absolute bias and RMSE by 80.15% and 36.55%. Using that midpoint for ordinary estimation increased mean absolute bias to 0.010940 pp. The ordinary change from 0.000650 to 0.000624 for the overall estimator is small relative to sampling noise. The first inventory comparison even showed an increase. There is no established improvement in unconditional bias.

**What got narrower.** Mean width fell 39.59% with ordinary assignment and 0.92% under equal stop weights. At 24 and 36 it rose 25.16% and 30.25%. At 48 it fell 41.52%. On the original problem cell, [paired draws](../../results/strata48/adaptive_external.csv) gave 9,077 versus 11,776 hits out of 12,000 (75.64% → 98.13%). Width increased from 2.0148 to 2.6553 pp. With the new width and no shift there were 11,604 hits. The minimum on the second window was 96.41% with lower bound 95.89%. Separate minimum coverage values for the two streams across all 24 cells were 96.67% and 96.15%.

### Rare stops and resource use

Per window, each stream has 100,000 ordinary assignments. We use them for the overall results, frequencies and costs. For 0.2 and 0.3 pp at 24 and 36, plus 0.4 pp at 24, the [conditional sampler](../../src/strata48_rare.py) supplies 6,000 accepted draws per cell per stream. All other cells use ordinary assignments. The [replay](../../src/strata48_replay.py) records stream seeds and [proposal counts](../../results/strata48/adaptive_external_proposals.csv). It shares the permutation of the nine records across chips. A Gaussian tilt around a grid of candidate means concentrates proposals on small variances. Weight each permutation by the product of slot normalizers, reject repeated chips and wrong stops, then accept inversely to the marginal proposal mass. For 36, the 24-chip check must have failed. Fill later positions uniformly without replacement. This simulation uses the full frame. The live estimator uses only the recorded sample and optional inventory.

As a check on the sampler, ordinary assignments alone at 0.4 pp and 24 gave 991 → 1,301 hits out of 1,327 on the first window and 771 → 991 out of 1,029 on the second. Adaptive ordinary-subset coverage was 98.04% and 96.31%, close to the conditional 98.13% and 96.41%.

The 24, 36 and 48 labels refer to the stopping decision. Reserve 24, 24, 30 or 36 chips for targets 0.5, 0.4, 0.3 or 0.2 pp respectively. The actual number measured is `max(k,n)`, at most 48. Each reserved chip uses nine records and each additional chip uses three. The paired ordinary means stayed at 45.26 chips and 306.77 records. These counts exclude the effort of obtaining the inventory. No XMC prices were applied.

## Reproduction

The [CLI](../../src/strata48.py) runs offline with Python 3.11+ and its standard library. Choose the scope and width before measurement for a frame larger than 96. XMC requires a source. For external data use the original JSON for blocks, or add [inventory](../../examples/strata48.json) with manufacturer totals in `sizes` summing to the frame size and a manufacturer label in `labels` for each reserved chip in order. The example is synthetic. Both width follow-ups require inventory. Use `--width adaptive` for the last comparison.

```sh
python3 src/strata48.py --group total
python3 src/strata48.py --group loss2016
python3 src/strata48.py --group loss2015 --family deletion
python3 src/strata48.py --view historical --family complete
python3 src/strata48.py --view historical_gap --source XMC2015 --omit block_11
python3 src/strata48.py --view gaps
python3 src/strata48.py --view budget
python3 src/strata48.py --family supplement
python3 src/strata48.py --view diagnosis --family complete --chip XMC2015_block_11
python3 src/strata48.py --view external_summary --group stops
python3 src/strata48.py --view external_summary --group stops --width compact
python3 src/strata48.py --view external_summary --group stops --width adaptive
python3 src/strata48.py --view external_summary --group ordinary --width adaptive
python3 src/strata48.py --view external --target-rmse 0.4 --stop 24 --width adaptive
python3 src/strata48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/strata48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope xmc --source XMC2015
python3 src/strata48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope external
python3 src/strata48.py --input examples/strata48.json --total 143 --target-rmse 0.5 --stop 24 --scope external --width adaptive
```

Rebuilding requires the [study dependencies](../../requirements.txt), a C++17 compiler and the original [data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download) in `raw/authentimem/`. The loader verifies its SHA-256. Run from the repository root.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/strata48_fit.py
python3.12 -B src/strata48_study.py --workers 4
python3.12 -B src/strata48_replay.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/strata48_replay.py --data raw/authentimem/data.mat --workers 4 --width compact
python3.12 -B src/strata48_replay.py --data raw/authentimem/data.mat --workers 4 --width adaptive
python3.12 -B src/strata48_report.py
python3.12 -B -m unittest discover -s tests -p test_strata48.py
```
