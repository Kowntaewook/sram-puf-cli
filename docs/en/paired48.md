# XMC bias, RMSE and coverage under year exclusion and shared fitting

[Reports](README.md) · [Korean edition](../ko/paired48.md) · [Study I](validation/PAIRED48_PLAN.md) · [Study II](validation/PAIRED48_FOLLOWUP.md) · [First results](../../results/paired48/summary.csv) · [Follow-up](../../results/paired48/blend_summary.csv)

**With one training year**, the follow-up blend reduced both errors in the 28 historical regressions. Across 176 cells, mean absolute bias fell 7.19%, RMSE 9.10% and width 12.07%. Eleven other cells lost on both errors. **With both years available**, the shared fit reduced both errors in 39 of the 46 historical regressions. Mean absolute bias, RMSE and width fell 4.92%, 0.46% and 1.18% overall. Both methods met the observed 95% coverage target in every cell, within 48 boards. Removing another training window exposed sensitivity to missing data.

## Why performance regressed

We fixed the groups from [fold48](fold48.md) before new draws. The [historical comparisons](../../results/paired48/historical.csv) use fold_excluded against legacy_excluded for the 28 joint regressions and fold_year against guard_year for the 46 absolute bias increases. Seven keys overlap. The following changes refer to these older comparisons. Bias, RMSE and full width are in percentage points (pp). Signed bias is estimated minus true panel mean.

**Year exclusion.** The five-term center lost part of the cancellation between corrections for three-start combinations, individual pairs and residuals. In XMC2015 window 04 it went from overestimation to underestimation. In XMC2016 the direction depended on the window. All 28 losses repeated in both old streams. Summed over these cells, squared bias increased by 0.044328 pp² and variance fell by 0.005221 pp². In 20 cells the fall in variance was insufficient to offset the bias increase. Both components increased in the other eight.

| Panel / window | Cells | Mean signed bias | Mean RMSE | Share of absolute bias increase |
|---|---:|---:|---:|---:|
| 2015 / 04 | 5 | +0.052519 → −0.057824 | 0.073268 → 0.074754 | 4.48% |
| 2016 / 03 | 4 | +0.011994 → +0.030157 | 0.060367 → 0.063584 | 12.28% |
| 2016 / 04 | 5 | +0.030883 → +0.045073 | 0.064490 → 0.076053 | 12.00% |
| 2016 / 06 | 4 | −0.005484 → −0.047354 | 0.062406 → 0.076690 | 28.32% |
| 2016 / 07 | 4 | −0.033083 → −0.065203 | 0.069777 → 0.089151 | 21.72% |
| 2016 / 08 | 2 | −0.001359 → +0.019490 | 0.066597 → 0.071612 | 4.28% |
| 2016 / 10 | 4 | −0.042001 → −0.067010 | 0.079292 → 0.089261 | 16.91% |

**Shared fit.** Variance and RMSE fell in all 46. Seventeen underestimates in XMC2015 windows 04, 07 and 10 accounted for 88.45% of the absolute bias increase. Of the 46, 41 increased in both old streams and 30 had a positive simultaneous lower bound on the increase. The 18 of those 30 directly represented in training received only 0.952% of the global bias weight, with no extra weight. On those 18, the global fit gave 0.016408 pp mean absolute bias and the target-specific fit gave 0.018646 pp. Combining them 70/30 gave 0.017080 pp, above the older 0.016063 pp. These [component and refit checks](../../results/paired48/ablation.csv) explain model behavior. They cannot identify a physical cause.

## Design and comparisons

The estimand is the finite panel mean mismatch rate over the 36 pairs of nine consecutive starts. Each of the two studies used two new random streams. Per panel and stream we generated six batches of 100,000 assignments for the primary windows and six more for additional windows. Only the six exact 0.5 pp / 48-board cells used conditional draws, 90,000 accepted per cell per stream. Overall and early-stop summaries retain their original frequencies. Invalid intervals count as misses. There were none.

The 72 exact stops and 56 additional-window cells form core128. Adding 24 overall and 24 early-stop summaries gives 176 equally weighted cells. These overlap. We average the absolute value of each cell's signed bias and separately average its RMSE. Arrows compare methods on identical draws within each study. The reference for transfer is fold_buffered, which retains the five-term center and the amended 0.2 pp radius. Shared results use fold_year. The two settings have different training information.

### Study I · Year exclusion

The [locked implementation](https://github.com/Kowntaewook/sram-puf-cli/commit/6c5ca43dffc88d5f82c82b40db01babf26028d26) fits seven coefficients to 64 cells of the other year only. Alongside an intercept and scaled third moment it uses pair and residual tail frequencies above 0.25 pp, signed and absolute deviations clipped at 0.2 pp and absolute deviations clipped at 0.8 pp. On the 27 directly represented historical losses, removing both frequencies raised development mean absolute bias from 0.040337 to 0.047570 pp and RMSE from 0.066674 to 0.071185 pp.

Let m be the fraction of absolute pair residuals in (0.05, 0.10] pp after removing individual start effects and h the scaled third moment. Add clip(m − 0.21h − 0.10, 0, 0.05) to the half-width. For each target take the largest 96.5th percentile of absolute error after subtracting this allowance across the training year's calibration cells and round up to 0.005 pp.

| Group | Mean absolute bias | Mean RMSE | Mean width | Both lower | Both higher | Min coverage |
|---|---:|---:|---:|---:|---:|---:|
| total | 0.026980 → 0.024858 | 0.064569 → 0.058976 | 0.387500 → 0.351050 | 99 / 176 | 28 | 95.409% |
| transfer28 | 0.049674 → 0.040455 | 0.077505 → 0.066449 | 0.397143 → 0.338890 | 28 / 28 | 0 | 95.409% |
| other148 | 0.022686 → 0.021908 | 0.062121 → 0.057562 | 0.385676 → 0.353350 | 71 / 148 | 28 | 96.395% |
| core128 | 0.028584 → 0.026123 | 0.065793 → 0.060175 | 0.387500 → 0.350373 | 76 / 128 | 23 | 95.409% |
| XMC2015 | 0.030894 → 0.030380 | 0.065114 → 0.062139 | 0.372500 → 0.375116 | 39 / 88 | 24 | 96.395% |
| XMC2016 | 0.023066 → 0.019336 | 0.064023 → 0.055812 | 0.402500 → 0.326983 | 60 / 88 | 4 | 95.409% |
| seven | 0.013756 → 0.008879 | 0.059486 → 0.051065 | 0.394286 → 0.340613 | 5 / 7 | 0 | 99.481% |
| prior22 | 0.023179 → 0.024465 | 0.063484 → 0.061090 | 0.385455 → 0.358747 | 10 / 22 | 7 | 95.409% |
| prior14 | 0.027729 → 0.027747 | 0.065418 → 0.060285 | 0.399286 → 0.330131 | 7 / 14 | 0 | 98.359% |
| window02 | 0.096897 → 0.104895 | 0.106499 → 0.114529 | 0.340000 → 0.371381 | 0 / 1 | 1 | 96.395% |
| rare | 0.029225 → 0.025566 | 0.073048 → 0.065199 | 0.410000 → 0.353411 | 4 / 6 | 1 | 98.359% |

All 28 improved against fold_buffered. Eight still had both errors above legacy_excluded. Twenty-eight new joint losses outside transfer28 and an increase from 154 to 158 cells at or above 99% coverage motivated Study II.

### Study I · Shared fit

The [constrained fit](../../src/paired48_fit.py) limits each of 32 development cells per target to 98% of its fold_year absolute bias and 99.8% of its RMSE. These are training limits. We fit a width adjustment from percentile ratios using 96% cell-mean products and 4% second moments, clip the adjustment to [−20%, +25%] and recalibrate target and stop margins.

| Group | Mean absolute bias | Mean RMSE | Mean width | Both lower | Both higher | Min coverage |
|---|---:|---:|---:|---:|---:|---:|
| total | 0.006415 → 0.006100 | 0.052703 → 0.052459 | 0.240353 → 0.237525 | 150 / 176 | 0 | 95.188% |
| shared46 | 0.010773 → 0.010524 | 0.055141 → 0.054831 | 0.247572 → 0.245124 | 39 / 46 | 0 | 95.239% |
| other130 | 0.004873 → 0.004534 | 0.051840 → 0.051619 | 0.237799 → 0.234837 | 111 / 130 | 0 | 95.188% |
| core128 | 0.006377 → 0.006048 | 0.053250 → 0.053008 | 0.243360 → 0.240771 | 109 / 128 | 0 | 95.188% |
| XMC2015 | 0.009271 → 0.008809 | 0.055496 → 0.055195 | 0.249822 → 0.246921 | 78 / 88 | 0 | 95.188% |
| XMC2016 | 0.003559 → 0.003391 | 0.049909 → 0.049722 | 0.230884 → 0.228130 | 72 / 88 | 0 | 95.298% |
| seven | 0.000582 → 0.000540 | 0.049460 → 0.049318 | 0.241314 → 0.233640 | 3 / 7 | 0 | 95.941% |
| prior22 | 0.009459 → 0.009178 | 0.056251 → 0.055899 | 0.249405 → 0.252182 | 18 / 22 | 0 | 95.298% |
| prior14 | 0.001067 → 0.000946 | 0.050809 → 0.050674 | 0.240909 → 0.235551 | 9 / 14 | 0 | 95.412% |
| window02 | 0.016569 → 0.014264 | 0.051900 → 0.051800 | 0.230293 → 0.231982 | 1 / 1 | 0 | 97.246% |
| rare | 0.004329 → 0.004058 | 0.057825 → 0.057608 | 0.304949 → 0.279242 | 2 / 6 | 0 | 95.188% |

RMSE fell in all 176. Within shared46 it fell 0.56% on average and absolute bias fell 2.31%. The paired bounds supported 32 bias reductions and 45 MSE reductions. Seven absolute biases rose, including two supported increases in XMC2015 window 08 at 0.4 pp, overall and early. Across all 176, 26 absolute biases rose, four with support. Against the older guard_year, 12 of the 46 beat both errors. See the [individual comparisons](../../results/paired48/diagnosis.csv).

### Study II · Blended transfer

We [fixed the blend](https://github.com/Kowntaewook/sram-puf-cli/commit/7a3d6b217647bbe8fee97967dc0d74b4025d218e) before the next draws. It uses 25% fold_buffered and 75% paired_transfer everywhere. The allowance now uses 0.23 in place of 0.21. Multiply each training cell's residual 96th percentile by √(n/24) for n reserved boards. Use the maximum over all 88 cells of that training year, multiply by √(24/n), round up to 0.005 pp and add the allowance. The first attempt stopped during pooling. We [preserved distinct batch identifiers](https://github.com/Kowntaewook/sram-puf-cli/commit/87e835877b6dcc58d6f31410488c817bb6e15c43) and reran the same seeds and rules.

| Group | Mean absolute bias | Mean RMSE | Mean width | Both lower | Both higher | Min coverage |
|---|---:|---:|---:|---:|---:|---:|
| total | 0.027008 → 0.025066 | 0.064585 → 0.058706 | 0.387500 → 0.340744 | 100 / 176 | 11 | 95.566% |
| transfer28 | 0.049745 → 0.042806 | 0.077538 → 0.067843 | 0.397143 → 0.339107 | 28 / 28 | 0 | 95.598% |
| new28 | 0.029674 → 0.034878 | 0.063419 → 0.063777 | 0.367857 → 0.342914 | 0 / 28 | 11 | 95.566% |
| core128 | 0.028618 → 0.026529 | 0.065802 → 0.059945 | 0.387500 → 0.340152 | 76 / 128 | 10 | 95.566% |
| XMC2015 | 0.030931 → 0.030528 | 0.065149 → 0.061454 | 0.372500 → 0.350025 | 39 / 88 | 11 | 95.566% |
| XMC2016 | 0.023086 → 0.019605 | 0.064020 → 0.055958 | 0.402500 → 0.331463 | 61 / 88 | 0 | 95.598% |
| seven | 0.013749 → 0.009288 | 0.059482 → 0.051224 | 0.394286 → 0.330306 | 5 / 7 | 0 | 99.129% |
| prior22 | 0.023194 → 0.023876 | 0.063476 → 0.060067 | 0.385455 → 0.344447 | 10 / 22 | 0 | 95.598% |
| window02 | 0.096941 → 0.102904 | 0.106533 → 0.112001 | 0.340000 → 0.353196 | 0 / 1 | 1 | 95.566% |
| rare | 0.029273 → 0.026492 | 0.073045 → 0.065190 | 0.410000 → 0.346239 | 4 / 6 | 1 | 98.519% |

- In transfer28 the blend reduced mean absolute bias by 13.95% and RMSE by 12.50%. Both improvements had positive paired lower bounds in every cell. Overall, 100 absolute biases and 165 RMSEs improved. In prior22, mean absolute bias rose 2.94% while RMSE fell 5.37%.
- On the **same Study II draws**, paired_transfer had 30 joint losses and the blend had 11. The latter are all in XMC2015, four in 02, three in 04 and four in 11. Among the 28 newly worse cells fixed after Study I (new28), 17 recovered on RMSE alone. All 28 still had higher absolute bias than fold_buffered.
- Against paired_transfer in Study II, the blend cut width by 2.94% and RMSE by 0.49% while raising absolute bias by 0.79%. Its advantage is fewer joint regressions and narrower intervals. [Full replay](../../results/paired48/blend.csv)

## Coverage and uncertainty

Mean excess is the average of max(observed coverage − 95%, 0). It fell 5.41% for the blend and 23.75% for the shared fit relative to their respective references. Mean transfer coverage remains high because a single training-year maximum must accommodate difficult windows. In Study I, applying only the new width to the old center missed 95% in eight transfer cells and one shared cell. Changing only the center missed in two and zero respectively.

| Study | Method | Width | Mean coverage | Min coverage | Min simultaneous lower | Cells ≥95% | Cells ≥99% |
|---|---:|---:|---:|---:|---:|---:|---:|
| I | fold_buffered | 0.387500 | 99.574% | 95.254% | 95.187% | 176 | 154 |
| I | paired_transfer | 0.351050 | 99.421% | 95.409% | 95.343% | 176 | 158 |
| I | fold_year | 0.240353 | 97.074% | 95.160% | 94.983% | 176 | 1 |
| I | paired_year | 0.237525 | 96.581% | 95.188% | 95.011% | 176 | 0 |
| II | fold_buffered | 0.387500 | 99.572% | 95.267% | 95.199% | 176 | 154 |
| II | paired_transfer | 0.351076 | 99.419% | 95.420% | 95.354% | 176 | 160 |
| II | blend_transfer | 0.340744 | 99.325% | 95.566% | 95.500% | 176 | 148 |

| Method | First min | Second min | First min simultaneous lower | Second min simultaneous lower |
|---|---:|---:|---:|---:|
| paired_transfer | 95.427% | 95.391% | 95.333% | 95.297% |
| paired_year | 95.233% | 95.143% | 94.983% | 94.890% |
| blend_transfer | 95.542% | 95.575% | 95.449% | 95.483% |

The lowest pooled blend coverage occurred in XMC2015 window 02 at 0.2 pp overall (1,146,787 / 1,200,000). The shared minimum occurred in XMC2015 window 08 at 0.5 pp with 48 boards (171,339 / 180,000). Both shared streams individually cleared 95% observed coverage but the simultaneous lower bounds at that cell fell below 95% in both. Pooled bounds use one-sided Wilson limits with Bonferroni correction across 176 cells per method. Paired normal intervals use sums and differences of signed biases across 352 quantities and MSE differences across 176 cells per comparison. These quantify Monte Carlo uncertainty conditional on the panels.

## Generalization and costs

The first two columns below are absolute gaps between the average evaluation and training errors over both year directions on core128. The other columns summarize 20 refits that exclude the entire evaluation year and one further training window in turn. This stress test evaluates centers only. [Original sensitivity](../../results/paired48/sensitivity.csv) · [Blend sensitivity](../../results/paired48/blend_sensitivity.csv)

| Method | Bias gap | RMSE gap | Deletion bias | Deletion RMSE | Worst deletion bias |
|---|---:|---:|---:|---:|---:|
| fold_buffered | 0.001058 | 0.000524 | 0.032346 | 0.068176 | 0.061893 |
| paired_transfer | 0.000808 | 0.000360 | 0.035303 | 0.066566 | 0.101084 |
| blend_transfer | 0.000942 | 0.000450 | 0.034157 | 0.065203 | 0.091286 |

The pooled gaps remain below fold_buffered, far below the earlier 0.081957 pp bias gap. But averaging masks opposite signs. The absolute bias gap for 2015 → 2016 rose from 0.00481 to 0.00843 pp, and for 2016 → 2015 from 0.00693 to 0.01031 pp. Removing a training window reduced mean RMSE relative to fold_buffered but increased mean and worst absolute bias. Omitting XMC2015 window 02 gave the blend's worst result. Settings were informed by both historical panels. The assignments are new, the hardware is reused and broader generalization remains unverified.

We retained the primary estimator and stop, 24, 30 or 36 reserved boards with nine starts and 160 bit draws each, and three starts on each additional board reached. The union never exceeded 48 boards. The [Study I cost audit](../../results/paired48/cost.csv) covered the first 1,250 allocations per primary batch, 180,000 cases per panel. All 288 batch, window and target combinations had the same costs under the matched methods. Study II reuses the plan and records without separate billing.

- XMC2016 averaged 33.14 boards. Relative to fixed46, modeled total cost fell from KRW 1,906,135 to 1,361,178 (28.59%) and added cost from KRW 631,211 to 86,254.
- XMC2015 averaged 32.45 boards. Total cycles fell from 3,236.32 to 2,254.30 (30.34%) and added cycles from 1,176.64 to 194.62. There is no comparable price basis. The savings come from the existing measurement schedule.

## Reproduction

The CLI uses the Python 3.11+ standard library. For a recorded run choose the training year with `--source` before sampling and add `--blend` for Study II. Using only `--source` selects the first transfer candidate. Omitting both selects shared training. The sample input illustrates the format.

```sh
python3 src/paired48.py --group total
python3 src/paired48.py --group transfer28 --method paired_transfer
python3 src/paired48.py --group shared46 --method paired_year
python3 src/paired48.py --group core128
python3 src/paired48.py --group seven --sample confirm
python3 src/paired48.py --view historical --group transfer28
python3 src/paired48.py --view historical --group shared46
python3 src/paired48.py --view diagnosis --group shared46 --format csv
python3 src/paired48.py --view diagnosis --group transfer28 --format json
python3 src/paired48.py --view ablation --group transfer28
python3 src/paired48.py --view sensitivity
python3 src/paired48.py --view calibration --chip XMC2016_block_07
python3 src/paired48.py --view rare --method paired_year
python3 src/paired48.py --view blend_summary --group total
python3 src/paired48.py --view blend_summary --group new28
python3 src/paired48.py --view blend --group transfer28 --method blend_transfer
python3 src/paired48.py --view blend_sensitivity
python3 src/paired48.py --view budget
python3 src/paired48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/paired48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --source XMC2015
python3 src/paired48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --source XMC2015 --blend
python3 src/paired48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24
```

Use a clean copy with the saved CSVs, a C++17 compiler and [research dependencies](../../requirements.txt) for the following commands. The final audit refits with SciPy (tested with 1.13.1). It writes the reconstructed calibration table, so run it last. If floating-point differences change the file hash, keep the original frozen table for further validation.

```sh
python3.12 -B src/paired48_ablation.py --workers 2
python3.12 -B src/paired48_study.py ordinary --workers 2
python3.12 -B src/paired48_study.py rare --workers 2
python3.12 -B src/paired48_study.py extra --workers 2
python3.12 -B src/paired48_report.py
python3.12 -B src/paired48_followup.py --calibrate
python3.12 -B src/paired48_followup.py --workers 2
python3.12 -B src/paired48_followup_report.py --workers 2
python3.12 -B -m unittest discover -s tests -p test_paired48.py
python3.12 -B src/paired48_audit.py --workers 2
```
