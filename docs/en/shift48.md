# Bias and RMSE under changes in chip composition

[Reports](README.md) · [Korean](../ko/shift48.md) · [Previous study](variance48.md) · [XMC plan](validation/SHIFT48_PLAN.md) · [Composition plan](validation/SHIFT48_MIXTURE.md) · [Follow-up](validation/SHIFT48_FOLLOWUP.md) · [Ablation](validation/SHIFT48_ABLATION.md) · [Tables](../../results/shift48/)

**The eight XMC regressions improved by 5.84% in mean absolute bias and 1.45% in mean RMSE.** After removing half the low scores on AuthentiMem, the first new estimator reduced these errors by 48.84% and 24.74% under equal stop weights. Both comparisons retained measurement costs, the 48-chip cap and interval widths. These are new random allocations of previously studied chips.

## Why the eight errors rose

For starting error e and additional correction u, the change in MSE equals Var(u) + 2 Cov(e,u) + the change in squared bias. The [historical replay](../../results/shift48/historical.csv) compares variance with strata. Values are means in millionths of a squared percentage point.

| Year / window | Cells | Var(u) | 2 Cov(e,u) | Change in variance | Change in squared bias |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2015 / 03 | 2 | 54.24 | −101.47 | −47.23 | +48.56 |
| 2015 / 08 | 1 | 52.77 | −75.57 | −22.80 | +25.31 |
| 2016 / 06 | 2 | 286.04 | −207.30 | +78.74 | +26.41 |
| 2016 / 08 | 3 | 81.49 | −12.99 | +68.50 | +0.09 |

In 2015 the increase in squared bias exceeded the variance reduction. In 2016 the increment was highly variable in window 06 and weakly correlated with the old error in 08. Two of eight rows showed joint losses with both adjusted comparison intervals excluding zero. Both represent the same 24-chip prefix for targets 0.4 and 0.5 in window 06. Rows can overlap.

## XMC paired comparison

We [froze the correction](https://github.com/Kowntaewook/sram-puf-cli/commit/528c75943620812d21129897a54efe4a2e2446e7) after [fitting](../../src/shift48_fit.py) 93 candidate terms from the historical pilot with 2,800 assignments per cell, reusing some rare draws. One coefficient rounded to zero. Penalties cover both errors, excess variance in the eight, earlier regressions and gaps between training and evaluation. Live changes are limited to 15% of the prior half-width. Both years informed development. Only the two base candidates are refitted in the omission checks.

[Results](../../results/shift48/summary.csv) compare variance → shift in percentage points. Each row averages absolute signed mean errors and RMSE over cells. Wins and losses count joint changes.

| Group | Cells | Absolute bias | RMSE | Wins / losses |
| --- | ---: | ---: | ---: | ---: |
| loss8 | 8 | 0.012431 → 0.011706 | 0.051621 → 0.050873 | 7 / 0 |
| loss8 × 10 | 80 | 0.013683 → 0.013005 | 0.052005 → 0.051269 | 61 / 1 |
| loss11 | 11 | 0.008727 → 0.007567 | 0.048623 → 0.048442 | 11 / 0 |
| loss11 × 10 | 110 | 0.008976 → 0.007816 | 0.048950 → 0.048762 | 110 / 0 |
| prior94 | 94 | 0.014498 → 0.013938 | 0.050506 → 0.050033 | 71 / 1 |
| loss2015 | 4 | 0.040614 → 0.039655 | 0.062213 → 0.061891 | 4 / 0 |
| loss2016 | 4 | 0.002662 → 0.002499 | 0.045479 → 0.044948 | 3 / 0 |
| complete | 176 | 0.015622 → 0.015309 | 0.051470 → 0.051057 | 104 / 2 |
| deletion | 1,760 | 0.016532 → 0.016147 | 0.051831 → 0.051410 | 1,108 / 52 |
| holdout | 8 | 0.032667 → 0.032667 | 0.066548 → 0.066548 | 0 / 2 |
| supplement | 1,872 | 0.023528 → 0.023305 | 0.056862 → 0.056442 | 829 / 304 |

- [All eight](../../results/shift48/diagnosis.csv) had lower variance and RMSE. The new increment contributed 44.105 and twice its covariance contributed −96.426 in the units above. Absolute bias rose 0.000034 pp at XMC2016 window 08, target 0.5, early stops. Signed bias crossed zero and the adjusted comparison includes zero. The streams had seven and five joint improvements. Five of the eight pooled rows showed both gains with intervals excluding zero.
- Across all 176 cells mean absolute bias fell 2.01% and RMSE fell 0.80%. Both adjusted intervals support 100 of 104 joint gains and both new joint losses. The two losses occur at 48 chips in window 08 at target 0.5 in both years. First-window changes round away and neither joint loss there clears both intervals. Against strata, 89 of the previous 94 wins and all eight earlier window 02 wins remain joint wins. Among the older eleven, variance fell in five versus the previous estimator, while both errors fell in all eleven.
- [Maximum RMSE gaps](../../results/shift48/gaps.csv) over ten omissions fell from 0.004757 to 0.004557 pp with 2015 training and from 0.007136 to 0.006874 pp with 2016 training. Each compares the remaining training cells with 64 core cells of the other year.
- Minimum [coverage](../../results/shift48/stops.csv) was **97.33%, 97.28%, 97.30%** at 24, 36 and 48 chips respectively, 888 cells each. The lowest adjusted one-sided Wilson limit was 97.09%. Complete mean width stayed at 0.331016 pp.
- In 180,000 [cost trials](../../results/shift48/budget.csv) per panel, mean devices were 32.46 and 33.14. Compared with fixed46, 2015 power cycles fell from 3,236.42 to 2,254.30 (30.35%) and modeled 2016 cost from KRW 1,906,183 to 1,361,417 (28.58%). Costs were identical to variance.

## Why absolute bias reached 0.29085 pp

In both AuthentiMem RTNV windows (columns 2–10 and 11–19), the reference averages all 36 record pairs on every retained chip. The [previous partial estimator](variance48.md) adds a permutation adjustment and two fixed frequency corrections to the reserved mean. Removing 40 of 80 chips below 1% changes the fraction below 3% from 171/345 to 131/305 and the fraction at or above 9% from 9/345 to 9/305. The resulting expected ordinary bias is

`3.45 × (131/305 − 171/345) − 5.5 × (9/305 − 9/345) = −0.247014 pp`.

The historical ordinary bias was −0.246835 pp. Under equal stop weights all 24 signed biases were negative. Their [mean components](../../results/shift48/composition_bias.csv) were −0.162906 pp from the reserved mean after conditioning on the stop, −0.000090 from block permutations and −0.127855 from fixed frequencies. The ten rare cells averaged −0.353230 pp. Thus 0.290851 pp describes a different weighting from ordinary operation.

## External comparisons

Both fitted models use the mean of the reserved chip scores and any reached continuation triples, observed band shares, and the measurement plan. They read no manufacturer, chip ID or historical fractions. Frame size enters only the width. The [fit](../../src/shift48_pilot.py) uses both windows of the original 345 chips, thin_low (305) and thin_high (341, four of nine scores at or above 9% removed). Coefficients retain information about these panels. We penalized ordinary and conditional squared biases separately for each composition, window and target. The pilot combined 24,000 ordinary draws per frame and 1,500 independent draws for each rare stop.

- [First comparison](https://github.com/Kowntaewook/sram-puf-cli/commit/860beabfe6d2443f9a5080c3f88489657e63496f) used 16 terms in mix, including changes in slope at observed low fractions of 10%, 20% and 25%. In four additional 325-chip frames, we removed 20 at random from all chips, below 1%, from 1% to below 3% or from 6% to below 9%. These four removals use the same IDs in both windows based on the first window. The two earlier thinning checks use window-specific draws. In [168 cells](../../results/shift48/mixture_summary.csv), mix reached at least 95.33% coverage. The low-score comparison went from 0.290831 to 0.148801 pp for absolute bias and 0.370097 to 0.278524 pp for RMSE. In upper20 absolute bias rose 20.78% and the lowest adjusted coverage limit was 94.49%.
- [Follow-up](https://github.com/Kowntaewook/sram-puf-cli/commit/3ed62b61dfd7e22f34e8d9f4d969651f0602bbd5) used 23 terms in tilt, adding the 6% to below 9% share and interactions with the stopping plan. We regularized three slopes and adjusted weights on the same three development scenarios. We added mixed20, deleting ten low and ten upper scores. In [upper20](../../results/shift48/followup.csv), window 11–19, target 0.2, 36 chips, both fitted models covered 5,705/6,000 (95.08%). The second stream reached 94.77%. All 138 misses of tilt in the first stream occurred when the sample maximum truncated an otherwise covering estimate. A sample selected for low variability can omit much of the population range.
- [Final ablation](https://github.com/Kowntaewook/sram-puf-cli/commit/7a47cd59a3063ac167d4487b5f8390c6a9090457) removed the sample range constraint for mix_free and tilt_free while keeping the physical 0–100% bound. Coefficients, widths, measured data per draw and budgets stayed fixed. The primary comparison is partial → tilt_free. Use extrapolation only to investigate these known panels.

Each evaluation used two new streams per composition. Each window had 50,000 ordinary allocations per stream and 3,000 independent draws per rare cell. Ordinary averages weight eight window-target combinations equally, retaining natural stop frequencies. Stop averages weight 24 cells equally. Only ordinary draws determine costs. Paired estimates used the same assignments. At an early stop k with n reserved chips, the actual cost covers max(k,n) chips.

### Removing the observed range constraint

A [paired audit](../../results/shift48/clipping.csv) attributes all 295 misses in the earlier upper20 cell to clipping at the sample maximum. On [new allocations](../../results/shift48/ablation.csv), tilt covered 5,702/6,000 and tilt_free covered all 6,000 in that cell. Its RMSE fell from 0.32566 to 0.25036 pp but absolute bias rose from 0.02063 to 0.06248 pp. Over all 192 cells mean absolute bias rose slightly from 0.078139 to 0.078676 pp relative to tilt. The coverage gain did not require wider intervals.

[Stop-balanced results](../../results/shift48/ablation_summary.csv) compare partial → tilt_free. The fourth column reports the other unrestricted model separately. The last column gives minimum coverage for tilt_free.

| Composition | Absolute bias | RMSE | mix_free bias / RMSE | Minimum |
| --- | ---: | ---: | ---: | ---: |
| original | 0.041921 → 0.021558 | 0.246111 → 0.208559 | 0.024524 / 0.224681 | 99.65% |
| thin_low | 0.290466 → 0.171851 | 0.370055 → 0.294442 | 0.148950 / 0.278606 | 99.23% |
| thin_high | 0.076488 → 0.069788 | 0.249218 → 0.212561 | 0.070285 / 0.227818 | 99.22% |
| random20 | 0.051024 → 0.041228 | 0.246778 → 0.207576 | 0.040439 / 0.223354 | 99.41% |
| low20 | 0.138143 → 0.097991 | 0.271150 → 0.250817 | 0.084887 / 0.255718 | 99.86% |
| middle20 | 0.124257 → 0.095291 | 0.297303 → 0.227164 | 0.107210 / 0.241947 | 99.81% |
| upper20 | 0.096750 → 0.107696 | 0.260591 → 0.212151 | 0.120728 / 0.238548 | 99.17% |
| mixed20 | 0.040743 → 0.024004 | 0.233341 → 0.214067 | 0.031781 / 0.231635 | 99.63% |

[Overall results](../../results/shift48/aggregate.csv) compare partial → tilt_free in pp. Widths match. The last two columns refer to tilt_free.

| Stop or weighting | Cells | Absolute bias | RMSE | Width | Minimum | Adjusted lower |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 64 | 0.118574 → 0.083739 | 0.284195 → 0.250942 | 1.613619 | 99.17% | 98.84% |
| 36 | 64 | 0.113793 → 0.088788 | 0.267634 → 0.234343 | 1.587743 | 99.53% | 99.31% |
| 48 | 64 | 0.090055 → 0.063501 | 0.263626 → 0.199966 | 1.517618 | 99.59% | 99.53% |
| stops | 192 | 0.107474 → 0.078676 | 0.271818 → 0.228417 | 1.572993 | 99.17% | 98.84% |
| ordinary | 64 | 0.087162 → 0.066614 | 0.263191 → 0.206085 | 1.522495 | 99.52% | 99.46% |

- Mean absolute bias and RMSE fell **26.80% and 15.97%** with equal stop weights and 23.57% and 21.70% at ordinary frequencies. All 24 thin_low cells improved on both measures. The primary method reduced the two errors there by 40.84% and 20.43%. The simpler mix_free performed better in that scenario. The scenario is unknown in live use, so choose the estimator before sampling.
- Under equal stop weights seven of eight compositions improved on both errors. At upper20, absolute bias rose 11.31%. Across the 192 individual cells both metrics fell in 111 and rose in 19. Under ordinary frequencies five of eight compositions improved on both. Bias increased on original, upper20 and mixed20. Original ordinary bias went from 0.000502 to 0.016527 pp.
- Minimum coverage in the two streams was 99.16% and 99.12%. Coverage remains conservative. We counted invalid intervals as misses and used one-sided Wilson limits with Bonferroni adjustment within the original XMC families and within each external composition (24 stops or eight ordinary cells). Limits describe simulation uncertainty. Model selection, future lots and other devices remain untested by these bounds. These comparisons are exploratory, with repeated use of the same chips and several rounds of model development.

## CLI and reproduction

Run from the repository root. The standard-library CLI reads the included tables. Choose the scope and external method before acquisition. The sample JSON illustrates input format only.

```sh
python3 src/shift48.py --group loss8
python3 src/shift48.py --view historical --family complete --group loss8
python3 src/shift48.py --view diagnosis --group loss8
python3 src/shift48.py --family deletion --group loss11
python3 src/shift48.py --view gaps
python3 src/shift48.py --view budget
python3 src/shift48.py --view stops --method shift
python3 src/shift48.py --view composition_bias --change thin_low
python3 src/shift48.py --view mixture_summary --group stops --change thin_low
python3 src/shift48.py --view followup --method tilt --change upper20 --stop 36 --target-rmse 0.2
python3 src/shift48.py --view clipping
python3 src/shift48.py --view ablation_summary --group ordinary --method tilt_free
python3 src/shift48.py --view ablation_summary --group stops --method tilt_free
python3 src/shift48.py --view aggregate --method tilt_free
python3 src/shift48.py --schedule --total 143 --target-rmse 0.5 --seed 123
python3 src/shift48.py --input examples/center48.json --scope xmc --source XMC2016 --total 143 --target-rmse 0.5 --stop 24
python3 src/shift48.py --input examples/center48.json --scope external --estimator tilt_free --total 143 --target-rmse 0.5 --stop 24
```

Full reproduction needs [dependencies](../../requirements.txt), a C++17 compiler and the original [data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download) in `raw/authentimem/`. The reader verifies its checksum.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/shift48_fit.py
python3.12 -B src/shift48_study.py --workers 4
python3.12 -B src/shift48_pilot.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/shift48_mixture.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/shift48_pilot.py --data raw/authentimem/data.mat --workers 4 --follow
python3.12 -B src/shift48_mixture.py --data raw/authentimem/data.mat --workers 5 --follow
python3.12 -B src/shift48_mixture.py --data raw/authentimem/data.mat --workers 5 --ablation
python3.12 -B src/shift48_audit.py --data raw/authentimem/data.mat
python3.12 -B src/shift48_report.py
python3.12 -B -m unittest discover -s tests -p test_shift48.py
```
