# XMC estimator selection accuracy and transfer gaps

[Reports](README.md) · [Korean](../ko/rank48.md) · [Validation plan](validation/RANK48_PLAN.md) · [Previous study](switch48.md) · [Results](../../results/rank48/)

**Both absolute bias and RMSE fell in 33 of 38 previous losses.** In the other five, only RMSE fell. Across all 176 cells, accuracy rose from 57.79% for switch to 61.83% for rank. Mean absolute bias fell 1.88% and mean RMSE fell 0.81%. All 176 complete and 1,760 missing-window cells reached 95% observed coverage or better.

**The first check on a different boot window failed.** Coverage fell to 2.86% on XMC2016 using starts 2–10. After seeing that failure, we added a fallback to an earlier shared estimator. Its minimum coverage was 99.58% on new draws from the same window. We report this follow-up separately.

## Why the original nine and 29 got worse

We fixed the cells where switch had higher absolute bias and RMSE than regularized in the [previous comparison](../../results/switch48/diagnosis.csv). Nine came from the earlier 56 losses and 29 from the other 120 cells. The [historical decomposition](../../results/rank48/historical.csv) separates MSE changes into squared bias and variance.

- **Remaining nine.** Four targets each in XMC2016 windows 06 and 07, plus 0.3 pp at 48 boards in window 08, were worse with switch than with either fixed candidate. In 06 and 07, the mean blend displacement relative to regularized was −0.01007 and −0.00722 pp when selected. On skipped draws it would have been +0.00953 and +0.00457 pp. Selection pushed low estimates further down. Summed variance fell 0.000329 pp² while summed squared bias rose 0.001476 pp².
- **New 29.** XMC2015 windows 06 and 11 contributed four and 17 cells. XMC2016 windows 08, 10 and 11 contributed one, four and three. In every cell, regularized had the lowest two errors, followed by switch and then the blend. Squared bias explained 93.5% of the MSE increase. XMC2016 window 10 alone accounted for 67.2%. Both streams showed joint increases in nine of nine and 28 of 29. Adjusted bounds supported both increases in nine and 26 cells respectively.
- **XMC2015 as source.** Across the ten historical deletions, training absolute bias fell 0.000618 pp on average. Evaluation bias started lower and fell 0.000695 pp. This raised the [mean absolute gap](../../results/rank48/historical_gap.csv) by 0.000077 pp even as evaluation improved. Omitting 06, 07 or 08 contributed most to the increase.

## Selection rule and matched results

The [rule frozen before replay](https://github.com/Kowntaewook/sram-puf-cli/commit/a455ca8ad67889208c1a024a47edca59e7ecc38e) uses only reserved observations to choose between blend_transfer and regularized. We added an intercept, six linear terms and 29 products of standardized values from 12 features to the old direction score. Products are clipped to [−4, 4]. This lets the effect of cross-board dispersion depend on pair-score skew. The [coefficients and formula](../../src/rank48_method.py) require a score beyond ±0.15 in the direction of the blend displacement. We retained the displacement limit of 20% of the half width and the blend skew coefficient tolerance of 0.08 around −0.20.

The target is the mean bit mismatch over all boards and all 36 pairs of nine starts for each panel and window. Only after selection do we score against this reference. Accuracy gives one point for choosing the closer candidate by absolute error and half a point for a tie. Absolute bias is the absolute value of the mean signed error within a cell. RMSE is also calculated within each cell. We average cells with equal weight. The arrows compare switch to rank. Errors and widths are in percentage points.

| Fit | Group | Accuracy | Mean absolute bias | Mean RMSE | Both lower / higher |
| --- | --- | ---: | ---: | ---: | ---: |
| full | total | 57.79% → 61.83% | 0.022603 → 0.022178 | 0.057513 → 0.057050 | 106 / 4 |
| full | remaining9 | 39.68% → 47.91% | 0.047576 → 0.046207 | 0.071772 → 0.070657 | 5 / 0 |
| full | new29 | 58.66% → 67.18% | 0.026611 → 0.025715 | 0.057984 → 0.057267 | 28 / 0 |
| full | other138 | 58.78% → 61.61% | 0.020132 → 0.019867 | 0.056484 → 0.056117 | 73 / 4 |
| full | prior91 | 61.75% → 64.35% | 0.027466 → 0.027168 | 0.059832 → 0.059485 | 51 / 4 |
| full | prior46 | 59.16% → 62.31% | 0.029258 → 0.028701 | 0.060239 → 0.059809 | 30 / 0 |
| full | loss56 | 55.86% → 59.79% | 0.031698 → 0.031064 | 0.062019 → 0.061482 | 35 / 0 |
| full | core128 | 57.50% → 61.83% | 0.024355 → 0.023813 | 0.058820 → 0.058315 | 80 / 4 |
| full | rare | 59.80% → 63.74% | 0.020513 → 0.019927 | 0.063034 → 0.062573 | 5 / 0 |
| full | XMC2015 | 60.50% → 64.86% | 0.028186 → 0.027779 | 0.060126 → 0.059724 | 63 / 4 |
| full | XMC2016 | 55.07% → 58.79% | 0.017020 → 0.016576 | 0.054901 → 0.054375 | 43 / 0 |
| drop | total | 60.49% → 63.99% | 0.023336 → 0.022980 | 0.057843 → 0.057417 | 911 / 83 |
| drop | remaining9 | 51.74% → 57.77% | 0.046717 → 0.045829 | 0.071445 → 0.070581 | 45 / 0 |
| drop | new29 | 60.78% → 68.80% | 0.027356 → 0.026331 | 0.058332 → 0.057588 | 256 / 0 |
| drop | core128 | 60.27% → 63.96% | 0.024985 → 0.024533 | 0.059123 → 0.058667 | 692 / 72 |
| drop | XMC2015 | 60.50% → 64.80% | 0.028176 → 0.027715 | 0.060280 → 0.059824 | 618 / 70 |
| drop | XMC2016 | 60.48% → 63.18% | 0.018497 → 0.018245 | 0.055405 → 0.055010 | 293 / 13 |

[Full](../../results/rank48/summary.csv) and [drop](../../results/rank48/omissions.csv) share allocations. Drop omits one source window at a time. Prior91 tracks previous joint wins and prior46 the subset within the earlier 56. Core128 excludes the overlapping primary all and early aggregates. Rare covers six exact 0.5 pp / 48-board cells. These groups overlap.

- Selections changed in 21.47% of draws on a cell-weighted basis. The mean win rate divided by the mean change rate was 59.41%. Mean absolute error above the closer candidate fell 7.92%, from 0.005021 to 0.004623 pp. Relaxing only the margin gave 58.34% accuracy, adding the linear terms gave 57.08%, and including products gave 61.83%. Accuracy on the nine remained at 47.91%.
- In the [paired comparisons](../../results/rank48/diagnosis.csv), accuracy improved in 171 cells, absolute bias in 106 and RMSE in 172. Adjusted intervals supported 104 of the 106 joint gains and all four joint losses. The four losses were all in XMC2015 window 02, where accuracy dropped 4.71–6.40 pp. Within the 38, only absolute bias rose in all four targets of XMC2016 window 07 and at 0.5 pp / 48 boards in window 08.
- Across deletions, 911 cells improved on both errors, 83 worsened on both and 265 had identical decisions throughout. Of the 83 regressions, 67 remained after adjustment. Adjusted intervals supported accuracy gains in 165 complete and 1,365 deletion cells.

## Sensitivity to missing training windows

The [source comparisons](../../results/rank48/sensitivity.csv) use the retained 52 or 60 core keys for training and 64 opposite-year keys for evaluation. For each deletion we take the absolute difference between the two mean errors before averaging over ten deletions per year or 20 overall. Worst values are the largest evaluation means for each metric.

| Source | Method | Train absolute bias | Evaluation absolute bias | Bias gap | Evaluation RMSE | RMSE gap | Worst evaluation bias / RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| XMC2015 | switch | 0.0262879 | 0.0208526 | 0.0060949 | 0.0569153 | 0.0037806 | 0.0265612 / 0.0587405 |
| XMC2015 | rank | 0.0257630 | 0.0204670 | 0.0059556 | 0.0564602 | 0.0038451 | 0.0265612 / 0.0587405 |
| XMC2016 | switch | 0.0195177 | 0.0291166 | 0.0095990 | 0.0613297 | 0.0067117 | 0.0298171 / 0.0618463 |
| XMC2016 | rank | 0.0192862 | 0.0285982 | 0.0093120 | 0.0608739 | 0.0063902 | 0.0293390 / 0.0616134 |
| both | switch | 0.0229028 | 0.0249846 | 0.0078469 | 0.0591225 | 0.0052462 | 0.0298171 / 0.0618463 |
| both | rank | 0.0225246 | 0.0245326 | 0.0076338 | 0.0586671 | 0.0051176 | 0.0293390 / 0.0616134 |

With XMC2015 as source, the bias gap shrank 2.29% while the RMSE gap grew 1.70%. Evaluation RMSE fell faster than training RMSE, widening their separation. Across both directions, both gaps and both worst evaluation means fell. Each candidate was fitted to one source year with the designated window omitted. Feature, weight and threshold screening for the selector used both panels and historical losses. The experiment measures a fixed policy under source refits. It leaves generalization to an unseen year or new hardware open.

## Coverage and cost

| Fit | Method | Mean width | Mean coverage | Minimum | Lowest bound | Observed ≥95% |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| full | switch | 0.331020 | 99.3094% | 97.0635% | 97.0099% | 176 / 176 |
| full | rank | 0.331020 | 99.3372% | 97.1500% | 97.0972% | 176 / 176 |
| drop | switch | 0.331020 | 99.2912% | 95.8525% | 95.7786% | 1760 / 1760 |
| drop | rank | 0.331020 | 99.3183% | 95.8003% | 95.7260% | 1760 / 1760 |
| early window | switch | 0.432447 | 54.0754% | 2.8623% | 2.8246% | 4 / 8 |
| early window | rank | 0.432447 | 54.0754% | 2.8623% | 2.8246% | 4 / 8 |

Each panel and stream had 600,000 ordinary allocations for primary windows and another 600,000 for additional windows. Only the exact 0.5 pp / 48 cells used [conditional draws](../../results/rank48/proposals.csv), 90,000 per cell per stream. All, early and cost aggregates retain ordinary frequencies. Invalid intervals counted as misses and none occurred. The two stream minima for rank were 97.1308% and 97.1692% on complete fits, 95.8040% and 95.7967% on deletions. The lowest pooled deletion result came from holding out window 04 of XMC2016 and evaluating window 02 of XMC2015 at 0.2 pp. This minimum was 0.0522 pp lower than switch.

One-sided Wilson lower bounds use Bonferroni correction per method over the respective 176, 1,760 or eight cells. Paired normal intervals adjust over twice the family size for signed bias sums and differences, and separately over the family size for MSE and accuracy contrasts. They reflect random allocation uncertainty on fixed panels. Mean coverage above 99% remains conservative.

[Cost checks](../../results/rank48/budget.csv) covered 180,000 allocations per panel. All 288 batch, window and target combinations retained the same measurement plan and read counts, peaking at 48 boards and averaging 32.41 and 33.15. Relative to fixed46, the existing plan reduced XMC2015 power cycles from 3,236.12 to 2,250.66 (30.45%) and XMC2016 modeled cost from KRW 1,906,250 to 1,361,867 (28.56%). The selector preserved these savings.

## Temporal failure and post-hoc fallback

The [original early window](../../results/rank48/holdout.csv) covers starts 2–10 on the same boards. It shares start 2 with the historical no_first schedule. The 0.4 and 0.5 pp targets use identical inputs for the two candidates in each year. Switch and rank chose the same center on every draw in all eight cells. The XMC2016 sample median already underestimated the frame mean by about 0.24 pp. Both corrections moved it lower.

After the failure we screened earlier estimators and [froze a separate fallback](https://github.com/Kowntaewook/sram-puf-cli/commit/a15b1326cb549856310b85376c0019b3617bdc17). For each board compute the population standard deviation across the scores of all 84 triples from nine starts. If at least half the reserved boards fall strictly between 0.05 and 0.20 pp, use the previous guard_shared center trained on both panels. The radius stays fixed. The [frame audit](../../results/rank48/support.csv) found at most ten such boards in any of the 20 original panel and window combinations. Sampling without replacement needs at least 12 qualifying boards in the smallest reservation of 24. The new window had 108 of 144 and 121 of 143.

The [follow-up](../../results/rank48/followup.csv) uses 1.2 million assignments per panel from new streams 20300711 and 20300721 on that same window. The arrows compare rank and the protected policy on identical draws. The ceiling gives the maximum coverage at this radius if we knew the truth and always chose the closer of the original two centers.

| Panel | Target | Fallback rate | Two-candidate ceiling | Coverage | Absolute bias | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| XMC2015 | 0.5 | 99.9291% | 98.0878% | 97.5686% → 99.7221% | 0.085423 → 0.035962 | 0.106036 → 0.075575 |
| XMC2015 | 0.4 | 99.9291% | 98.0878% | 97.5686% → 99.7309% | 0.085423 → 0.035602 | 0.106036 → 0.075324 |
| XMC2015 | 0.3 | 99.9866% | 98.5980% | 98.1755% → 99.8889% | 0.083373 → 0.036990 | 0.099640 → 0.068314 |
| XMC2015 | 0.2 | 99.9977% | 98.9873% | 98.6489% → 99.9583% | 0.081931 → 0.037413 | 0.095200 → 0.063004 |
| XMC2016 | 0.5 | 99.9998% | 28.9387% | 15.3444% → 99.5909% | 0.281308 → 0.029696 | 0.285838 → 0.067672 |
| XMC2016 | 0.4 | 99.9998% | 28.9387% | 15.3444% → 99.5801% | 0.281308 → 0.030177 | 0.285838 → 0.067930 |
| XMC2016 | 0.3 | 100.0000% | 16.0100% | 7.1924% → 99.7786% | 0.278894 → 0.028517 | 0.282363 → 0.060140 |
| XMC2016 | 0.2 | 100.0000% | 7.6124% | 2.8874% → 99.8918% | 0.277355 → 0.027325 | 0.280125 → 0.054401 |

The lowest simultaneous bound was 99.5651%. The stream minima were 99.5757% and 99.5845%. Always using the shared center gave mean absolute bias and RMSE of 0.032724 and 0.066532 pp, compared with 0.032710 and 0.066545 pp for the protected policy. Fallback rates above 99.929% explain the nearly identical performance. The improvement comes from the third estimator. This rule was developed after inspecting this same window and still needs independent validation. The comparison covers all-stop aggregates with complete training only. Coverage by individual stop or deletion remains untested in this window.

## Running the CLI and reproducing the comparison

The [CLI](../../src/rank48.py) requires only the standard library on Python 3.11+. Supply the source year chosen before measurement with `--source`. The `--omit` argument applies to the original two candidates. Live calculation includes the fallback. The fields `rank_choice` and `chosen` show the initial and final selections. A fallback reports `training=both_panels` and `omitted=none`, retaining the two-candidate settings in `rank_training` and `rank_omitted`.

```sh
python3 src/rank48.py --group total
python3 src/rank48.py --group remaining9
python3 src/rank48.py --group new29
python3 src/rank48.py --view historical --format csv
python3 src/rank48.py --view historical_gap --source XMC2015
python3 src/rank48.py --view diagnosis --group remaining9 --format json
python3 src/rank48.py --view diagnosis --family deletion --group new29 --omit block_04
python3 src/rank48.py --view complete --group rare --method rank
python3 src/rank48.py --view omissions --group total --omit any
python3 src/rank48.py --view sensitivity --source XMC2015
python3 src/rank48.py --view temporal --group total
python3 src/rank48.py --view followup --method protected
python3 src/rank48.py --view support
python3 src/rank48.py --view budget
python3 src/rank48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/rank48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --source XMC2015 --omit block_02
```

Full reproduction needs the [study dependencies](../../requirements.txt) and a C++17 compiler. The following commands rewrite the study tables. The [exploratory fit check](../../src/rank48_fit.py) uses 700 historical assignments per cell and penalizes errors, wrong choices and gap increases to recover the rounded coefficients of the final proposal. The feature set, scaling constants and margin were selected during development. The [original test](../../src/rank48_study.py) and [post-hoc replay](../../src/rank48_followup.py) run separately.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/rank48_fit.py --workers 4
python3.12 -B src/rank48_study.py --workers 4
python3.12 -B src/rank48_report.py
python3.12 -B src/rank48_followup.py
python3.12 -B -m unittest discover -s tests -p test_rank48.py
```
