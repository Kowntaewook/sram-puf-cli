# XMC bias and coverage with missing training windows

[Reports](README.md) · [Korean edition](../ko/resilient48.md) · [Plan](validation/RESILIENT48_PLAN.md) · [Full data](../../results/resilient48/summary.csv) · [Deletion results](../../results/resilient48/omissions.csv) · [Previous comparison](paired48.md)

**Leaving out a training window** reduced the previous method's minimum coverage to 45.48%. The new transfer estimator reached at least **95.65% in all 1,760 cells**. Mean absolute bias fell 27.07%, RMSE 9.00% and interval width 1.28% under deletion. We used the same measurements and at most 48 boards. Mean errors improved together in 17 of 20 training configurations. Individual regressions remain.

## Where the old errors came from

The [historical comparisons](../../results/resilient48/historical.csv) use the pooled assignments from 0e7c10a. We selected the cells before redrawing. Bias is estimated minus true mean, averaged over assignments. Errors and full interval widths are in percentage points (pp).

- **transfer11.** Compared with fold_buffered, blend_transfer overestimated in XMC2015 windows 02 and 11 and underestimated in 04. The four 02 cells accounted for 80.6% of the summed MSE increase. Across 11 cells, squared bias rose 0.007613 pp² while variance fell 0.002352 pp². The [development decomposition](../../results/resilient48/ablation.csv) shows that clipping board deviations added about 0.12–0.13 pp relative to the old fit. Other terms mostly offset it. The tail contribution in 04 was −0.0340 pp compared with −0.0092 in 02 and −0.0072 in 11. The remaining center shifts were −0.0131, +0.0056 and +0.0052 pp respectively. A uniform shift cannot fix both signs.
- **shared7.** These were the seven absolute bias increases in shared46 when paired_year replaced fold_year. Variance and RMSE fell in all seven. Only XMC2015 window 08 at 0.4 pp, overall and early, had simultaneous evidence for greater absolute bias. The [overall decomposition](../../results/resilient48/cancellation.csv) shows why. Less positive bias at 24 boards contributed −0.0000443 pp. Less negative bias at 36 boards contributed +0.0000690 pp. The latter weakened cancellation. The remaining five differences were too small to separate from simulation noise with these bounds. These mechanisms concern the estimator, and do not establish a physical cause.

## Changes and complete-data comparisons

The [frozen implementation](https://github.com/Kowntaewook/sram-puf-cli/commit/eb00f3372848e1639b0f0a217c78bfebbecf81b0) retains the primary estimate and stopping rule. Its separate verification estimate targets the finite panel mean bit mismatch rate over the 36 pairs of nine consecutive starts. Arrows compare identical draws against **blend_transfer** in the single-year setting and **paired_year** in the shared setting. Each cell has equal weight. We average absolute signed biases and cell RMSEs separately.

| Candidate | Group | Mean absolute bias | Mean RMSE | Mean width | Both lower | Both higher |
|---|---|---:|---:|---:|---:|---:|
| regularized | transfer11 | 0.057317 → 0.050873 | 0.079203 → 0.074465 | 0.353966 → 0.338655 | 11 / 11 | 0 |
| regularized | total | 0.025040 → 0.023503 | 0.058708 → 0.058013 | 0.340710 → 0.331053 | 84 / 176 | 56 |
| regularized | XMC2015 | 0.030498 → 0.028684 | 0.061461 → 0.060714 | 0.349992 → 0.326025 | 48 / 88 | 32 |
| regularized | XMC2016 | 0.019582 → 0.018322 | 0.055955 → 0.055312 | 0.331428 → 0.336081 | 36 / 88 | 24 |
| regularized | transfer28 | 0.042731 → 0.040408 | 0.067829 → 0.067234 | 0.339096 → 0.329050 | 10 / 28 | 17 |
| regularized | prior22 | 0.023881 → 0.026493 | 0.060063 → 0.061382 | 0.344454 → 0.330666 | 5 / 22 | 14 |
| joint_shared | shared7 | 0.000698 → 0.000614 | 0.052691 → 0.052073 | 0.248432 → 0.248432 | 4 / 7 | 0 |
| joint_shared | total | 0.006113 → 0.004600 | 0.052484 → 0.051704 | 0.237545 → 0.237545 | 154 / 176 | 0 |
| joint_shared | XMC2015 | 0.008815 → 0.006512 | 0.055240 → 0.054334 | 0.246967 → 0.246967 | 77 / 88 | 0 |
| joint_shared | XMC2016 | 0.003412 → 0.002688 | 0.049729 → 0.049073 | 0.228122 → 0.228122 | 77 / 88 | 0 |
| joint_shared | shared46 | 0.010545 → 0.008064 | 0.054870 → 0.053863 | 0.245179 → 0.245179 | 40 / 46 | 0 |
| joint_shared | prior22 | 0.009186 → 0.006640 | 0.055893 → 0.054741 | 0.252178 → 0.252178 | 17 / 22 | 0 |

**Transfer.** The [source fit](../../src/resilient48_fit.py) constrains movement of the scaled third-moment coefficient using a quadratic penalty of 0.2 times its squared distance from −0.20. It averages two corrections that differ by inclusion of log triple dispersion. Both extend the previous seven terms with median pair residual and two residual tail frequencies. The objective adds 1.5 times MSE and a diagonal penalty of 0.0001 to mean squared cell bias. The [radius](../../src/resilient48_method.py) uses 0.148√(24/n) plus an absolute profile adjustment capped at 0.085 pp for n reserved boards. The adjustment combines pair residual mass in (0.05, 0.10] pp with scaled moments of pair and triple scores. It is fixed across folds.

In transfer11, mean absolute bias fell 11.24% and RMSE 5.98%. Both changes were supported in all 11 by paired bounds. Across 176 cells, means fell 6.14% and 1.18%, and width fell 2.83%. Yet 56 other cells worsened on both errors, including 14 in XMC2015 window 04. In prior22, means rose 10.94% and 2.20%. Width rose 1.40% on XMC2016.

**Shared.** With both full panels, we adjusted the previous center with regularized linear and quadratic terms from 17 predictors. The fit covers 44 cells per target, including the 12 overall and early aggregates. Development absolute bias is capped at 80% of the previous value with a 0.000005 pp floor on that limit. RMSE is capped at 99.5%. Width stays unchanged. Removing aggregates from fitting increased development absolute bias for XMC2016 window 11 at 0.4 pp early from 0.0000075 to 0.0000847 pp. In XMC2015 window 08 the aggregate effect alone was small.

In shared7, mean absolute bias fell 12.07% and RMSE 1.17%. RMSE fell in all seven, absolute bias in four. The three increases were XMC2015 window 05 at 0.2 pp overall, XMC2015 window 11 at 0.4 pp / 48 and XMC2016 window 04 at 0.2 pp / 36. All three paired intervals included zero. The two 08 improvements were supported. Overall absolute bias fell 24.75% and RMSE 1.49%. RMSE fell in all 176. [Paired changes](../../results/resilient48/diagnosis.csv)

**Which baseline matters?** A [secondary replay](../../results/resilient48/original.csv) on the same assignments used the earlier controls that defined the losses. Relative to fold_buffered, 7 of 11 improved on both errors and all 28 of transfer28 retained both gains. Three 04 cells remained worse on both. Relative to fold_year, 2 of 7 and 41 of shared46 improved on both. This check was added after the primary results.

## Removing one source window

For each training year we dropped each of ten windows and refit both centers on the remaining 52 or 60 development cells. We [recalibrated the control](../../results/resilient48/calibration.csv) on the remaining 68 or 84 cells with its original normalized 96th percentile rule. No omitted window contributed to these refits. We then evaluated all 88 cells of the opposite panel. Group names below denote the **evaluation year**. The shared method requires both complete panels. Only transfer was tested under deletion.

| Candidate | Group | Mean absolute bias | Mean RMSE | Mean width | Both lower | Both higher |
|---|---|---:|---:|---:|---:|---:|
| regularized | total | 0.033030 → 0.024088 | 0.064081 → 0.058312 | 0.335335 → 0.331053 | 1026 / 1760 | 486 |
| regularized | XMC2015 | 0.030966 → 0.028854 | 0.061852 → 0.060938 | 0.347992 → 0.326025 | 494 / 880 | 282 |
| regularized | XMC2016 | 0.035095 → 0.019322 | 0.066311 → 0.055685 | 0.322678 → 0.336081 | 532 / 880 | 204 |
| regularized | transfer11 | 0.057898 → 0.051041 | 0.079892 → 0.074734 | 0.352148 → 0.338655 | 99 / 110 | 9 |
| regularized | core128 | 0.034132 → 0.025761 | 0.065181 → 0.059579 | 0.334750 → 0.332487 | 712 / 1280 | 417 |

Mean absolute bias fell in 19 of 20 refits, RMSE in 18 and width in 11. Mean bias rose by 0.000536 pp when training without XMC2015 window 08. RMSE rose by 0.000045 pp without XMC2015 window 06 and 0.000259 pp without XMC2016 window 10. Average width on the 2016 evaluation panel rose 4.15%. The individual [deletion cells](../../results/resilient48/deletion.csv) include 486 joint regressions.

### Overfitting check on the historical development moments

The next table uses the original 128 development keys. Each gap is the **mean absolute difference** between training and evaluation errors over deletions. The last column takes the worst mean across refits. The row marked both averages the two directions. [Sensitivity and penalty ablation](../../results/resilient48/sensitivity.csv)

| Training year | Method | Absolute bias | RMSE | Bias gap | RMSE gap | Worst bias |
|---|---|---:|---:|---:|---:|---:|
| XMC2015 | blend_transfer | 0.036719 | 0.067502 | 0.018984 | 0.012710 | 0.091286 |
| XMC2015 | regularized | 0.021485 | 0.057151 | 0.006016 | 0.003973 | 0.026441 |
| XMC2016 | blend_transfer | 0.031595 | 0.062904 | 0.010662 | 0.007198 | 0.034572 |
| XMC2016 | regularized | 0.030010 | 0.062031 | 0.010104 | 0.007215 | 0.031371 |
| both | blend_transfer | 0.034157 | 0.065203 | 0.014823 | 0.009954 | 0.091286 |
| both | regularized | 0.025747 | 0.059591 | 0.008060 | 0.005594 | 0.031371 |
| both | unpenalized | 0.071004 | 0.091755 | 0.047237 | 0.035969 | 0.106918 |

Omitting XMC2015 window 02 changed the old skew coefficient from −0.1785 to −0.3729. Omitting 04 shifted it to −0.0564. Removing the new penalty while retaining its features made the worst bias 0.106918 pp. The penalty helps stabilize this basis. The 2016 training direction still has a slightly larger RMSE gap. With all windows, this direction's gap also rose from 0.006736 to 0.006899 pp. A smaller gap in every setting has not been demonstrated.

## Coverage and costs

| Data | Method | Mean coverage | Minimum | Minimum simultaneous lower bound | Observed ≥95% |
|---|---|---:|---:|---:|---:|
| full | blend_transfer | 99.320% | 95.558% | 95.493% | 176 / 176 |
| full | regularized | 99.280% | 97.1605% | 97.108% | 176 / 176 |
| full | paired_year | 96.574% | 95.164% | 95.069% | 176 / 176 |
| full | joint_shared | 96.794% | 95.517% | 95.346% | 176 / 176 |
| drop | blend_transfer | 97.637% | 45.484% | 45.301% | 1604 / 1760 |
| drop | regularized | 99.256% | 95.651% | 95.575% | 1760 / 1760 |

The limiting deletion was training without XMC2016 window 04 and testing XMC2015 window 02 at 0.2 pp overall (1,147,810 / 1,200,000). The two streams' minimum observed rates were 95.636% and 95.666%. The control had 156 misses, 141 after dropping 02 or 04. Its lowest coverage was in XMC2016 window 07 at 0.2 pp after dropping XMC2015 window 04. Absolute bias (0.13537 pp) exceeded half the mean width (0.12956 pp). For that cell the candidate reduced bias magnitude to 0.06975 pp and widened the interval to 0.30016 pp, reaching 96.914% coverage. Keeping the old radius and changing only the center missed in 39 cells. Keeping the old center and changing only the radius missed in 117. Mean coverage is still high. Complete-data shared coverage was lowest at XMC2015 window 08, 0.5 pp / 48 (171,930 / 180,000).

Two new streams each used six batches of 100,000 primary assignments and six additional batches per panel. Only six exact 0.5 pp / 48 cells used conditional draws, 90,000 accepted per cell per stream. Overall, early and cost summaries used ordinary frequencies. No invalid intervals occurred. Lower bounds use one-sided Bonferroni Wilson limits over 176 complete or 1,760 deletion cells per method. For complete-data paired differences we adjusted normal intervals for 352 signed bias sums and differences and separately for 176 MSE changes.

The [cost audit](../../results/resilient48/budget.csv) checked 180,000 allocations per panel. We reserved 24, 30 or 36 boards, each with nine starts and 160 bit draws, then used three starts on additional boards reached. All 288 matched batch/window/target comparisons retained their costs, with a peak of 48 boards. Relative to fixed46, the existing schedule saved 28.50% of modeled XMC2016 cost (KRW 1,906,307 to 1,363,038) and 30.48% of XMC2015 cycles (3,236.02 to 2,249.84). The estimator itself needs no extra acquisitions.

The historical panels informed feature exploration, the −0.20 prior and the fixed radius. The same evaluation draws are reused across deletions and some aggregate groups overlap. These Monte Carlo results quantify sensitivity to refitting on the existing panels. They do not prove coverage on a future chip family or manufacturing lot.

## Reproduction

The CLI uses Python 3.11+ and the standard library. Choose the available training year with `--source` and its missing window with `--omit` before measurement. Omit both for the shared fit. The sample input only illustrates the format.

```sh
python3 src/resilient48.py --group total
python3 src/resilient48.py --group transfer11 --method regularized
python3 src/resilient48.py --group shared7 --method joint_shared
python3 src/resilient48.py --view historical --group transfer11
python3 src/resilient48.py --view cancellation
python3 src/resilient48.py --view ablation --group shared7 --format csv
python3 src/resilient48.py --view diagnosis --method joint_shared --group shared7
python3 src/resilient48.py --view omissions --group total --omit any
python3 src/resilient48.py --view omissions --source XMC2015
python3 src/resilient48.py --view deletion --source XMC2016 --omit block_02 --group transfer11 --method regularized --format json
python3 src/resilient48.py --view sensitivity --source XMC2015
python3 src/resilient48.py --view original --method regularized --group transfer11
python3 src/resilient48.py --view budget
python3 src/resilient48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/resilient48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --source XMC2016 --omit block_02
python3 src/resilient48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --source XMC2016
python3 src/resilient48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24
```

To rebuild the results, use a clean copy with the included tables, the [research dependencies](../../requirements.txt) and a C++17 compiler. The audit and ablation both rebuild the development moments.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/resilient48_audit.py --workers 2
python3.12 -B src/resilient48_ablation.py --workers 2
python3.12 -B src/resilient48_study.py --workers 2
python3.12 -B src/resilient48_report.py
python3.12 -B src/resilient48_original.py --workers 2
python3.12 -B -m unittest discover -s tests -p test_resilient48.py
```
