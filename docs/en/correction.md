# When should we correct a stopped estimate?

[Experiment reports](README.md) · [Korean edition](../ko/correction.md)

After deciding how many boards to measure, we can keep the observed mean or subtract the error predicted from historical measurements under similar conditions. Only a comparison with the full records can tell us afterward which estimate was closer in an individual trial.

## Run the CLI

```sh
python3 puf.py correct --scores examples/xmc2016_scores.json --reference 101
python3 puf.py correct --scores examples/stm32_scores.json --reference 9
python3 puf.py correct --reference 9 --target-rmse 0.4 --trials 50000 --seed 20261216
python3 puf.py correct --chip XMC2016 --reference 101 --format csv
```

The [first example](../../examples/xmc2016_scores.json) stops at 24 boards. Its standard error (SE) is 0.3531 percentage points (pp). The middle 50% of board scores span 0.7565 pp, within the historical range for this SE band. Correction reduced error in 18 of 19 eligible splits. Subtracting 0.2668 pp from the observed mean of 4.1187% gives 3.8519%.

The [second example](../../examples/stm32_scores.json) stops at 36 boards with a similar SE of 0.3536 pp. The middle 50% span 2.6903 pp, above the historical upper limit of 0.8734 pp. The rule keeps the original mean of 4.5239%.

- Supply a JSON array of 24, 36 or 48 scores. Each score is the mean of the three pairwise mismatch rates from three records on one board. Enter 4 for 4%. Use `--scores -` for standard input.
- Use the 12 rows with k = 3 in the [balanced assignment table](../../results/base_blocks.csv) as a block. Randomly assign boards and apply a single random permutation of the nine positions to every block. Supply scores in measurement order. Aggregate scores alone cannot verify the assignment.
- Choose the reference explicitly. Use `--reference 101` for the mean over all 101 XMC boots or `--reference 9` for the mean over the nine candidates. File input defaults to 101. Choose 9 for the STM32 example.
- `--target-rmse` accepts 0.2, 0.3, 0.4 or 0.5 pp and defaults to 0.4. At 24 and 36 boards, stop if the sample SD divided by the square root of the board count is at most the target. Otherwise add a block. At 48 boards, stop regardless and set `threshold_met` to false if the threshold is still exceeded. Later scores play no role. This SE criterion cannot guarantee an upper bound on RMSE.
- Omitting `--scores` runs a simulation with 10,000 trials per condition by default. Use `--format json` or `--format csv` for machine-readable output. JSON for a single input is an array of one row.

## Decision rule

Use the [SE-only stopping rule](boot.md). Training uses XMC2015 with boot 2 replacing boot 1 in the nine candidates. At terminal SE s, the linear regression predicts signed error c = a + bs. When the checks pass, subtract c from the mean. A negative c raises the estimate.

1. **SE range.** Fit the regression on 50,000 XMC2015 draws per target. Use 10,000 draws from a different seed to set the minimum and maximum SE. Keep the raw mean outside that range.
2. **Score distribution.** Split historical SE at the 20th, 40th, 60th and 80th percentiles. Within each of the five bands, calculate the distribution of the interquartile range (IQR) of board scores, the 75th percentile minus the 25th. Require the observed IQR to lie between its historical 1st and 99th percentiles in the matching band. Quantiles use linear interpolation after sorting.
3. **Historical validation.** Randomly split the 144 XMC2015 boards into halves of 72 on 20 occasions. Refit the model and bands on one half and evaluate on the other, drawing 1,000 samples per half. A split qualifies if at least 20 evaluation cases pass the range checks in the same percentile band. Require at least 10 eligible splits, lower MSE in a majority of them and a positive unweighted average MSE reduction across splits.
4. **Output range.** Keep the original mean if the corrected estimate falls outside 0–100%. The decision function receives neither a chip name nor the full evaluation mean.

These thresholds are exploratory operating rules. They do not provide confidence intervals or probabilities of successful correction. See the [fitted coefficients and ranges](../../data/correction.json) and [split-level checks](../../results/correction_folds.csv).

## Results and failures

We evaluated four estimators on the same boards at the same stopping point. The table gives RMSE in pp for 50,000 trials per condition at target 0.4 pp and seed 20261216. Harm means an increase in absolute error among trials where the automatic rule applied correction.

| Panel and reference | Raw | By stopping size | Always linear | Automatic | Applied | Harm when applied |
|---|---:|---:|---:|---:|---:|---:|
| XMC2016, 101 boots | 0.3437 | 0.2102 | 0.1741 | 0.2484 | 77.468% | 24.82% |
| XMC2016, 9 candidates | 0.3202 | 0.2379 | 0.1995 | 0.2336 | 94.184% | 35.48% |
| STM32, 9 dates | 0.2917 | 0.3420 | 0.3226 | 0.2918 | 0.254% | 69.29% |

- **XMC2016, 101 boots.** The mean stopping size was 32.79. Automatic correction cut RMSE by 27.72% relative to the raw mean and reduced the share of errors above 0.4 pp from 21.69% to 6.27%. Yet correction would have helped in 86.22% of the 11,266 skipped trials, especially above the historical SE range. Always applying the linear fit gave the lowest RMSE.
- **STM32.** The IQR check blocked 49,873 trials. Removing only that check gave an RMSE of 0.3226 pp. Automatic selection avoided most of the loss from always correcting. Absolute error still increased in 88 of 127 applications, leaving the rule slightly worse than the raw mean.
- **Failure inside the historical range.** In the fourth SE band for the nine-boot XMC2016 reference, 11 of 19 eligible historical splits improved, so correction was allowed. Error then increased in 6,199 of 9,276 applications in 2016.
- **Sensitivity.** At target 0.2 pp the automatic RMSE for all 101 XMC2016 boots was 0.2456 pp, above target. Changing only the seed to 731939 for 50,000 trials at target 0.4 pp gave 0.2482 pp for XMC2016 with 101 boots and 0.2913 pp for STM32 with nine dates.

## Measuring benefit and reproducing the results

For raw error e = observed mean − full reference, the squared-error reduction is e² − (e − c)² = 2ec − c². Correction helps when e and c have the same sign and |c| < 2|e|. The value of e is available only for scoring.

- The [full comparison](../../results/correction.csv) labels the raw mean `raw`, subtraction of the historical mean error at 24, 36 or 48 boards `by_stop`, unconditional regression `linear` and automatic selection `auto`. The `no_iqr` control disables only the runtime IQR check. `prior_abs_error_pp` is the single absolute error from reusing the 2015 mean with no new measurements. For the full XMC2016 reference it was 0.1989 pp, below the automatic RMSE.
- In the [conditional results](../../results/correction_conditions.csv), positive `linear_gain_pp2` and `auto_gain_pp2` indicate MSE reductions relative to the raw mean. Reason, board count and SE band are separate groupings of the same trials. Do not add their counts. Harm rates use applied trials and missed opportunities use skipped trials. Empty denominators give blank cells.
- The [sample composition check](../../results/correction_stress.csv) kept the rule fixed and drew 20 subsets per panel, each with 72 XMC2016 or 60 STM32 boards and 1,000 trials. In all 20 XMC subsets, automatic selection beat the raw mean and trailed unconditional regression for both references. On STM32, it beat unconditional regression in all 20 and recorded 6 wins, 2 ties and 12 losses against the raw mean.
- Many XMC boards overlap across years. STM32 uses dates and XMC uses boot numbers. We inspected the evaluation distributions before choosing metrics, and the subsets overlap. Independent device populations still need validation. The XMC 101-boot study retains three records per board for analysis and performs all 101 physical reads. Selection alone saves no acquisition cost.

Run `python src/export_correction.py` in the [full reproduction environment](../../README.md#reproduce-the-research) to save the XMC2015 model first and regenerate both evaluation tables and examples. The CLI runs without NumPy.
