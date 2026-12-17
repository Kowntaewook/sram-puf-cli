# Do correction decisions survive shifts in the mean?

[Experiment reports](README.md) · [Korean edition](../ko/relative.md)

**Adding a constant to every score and the reference left the stopping size and correction decision unchanged in all 12.6 million paired trials with the relative rule.** The previous midpoint rule changed its decision 1,626,855 times. Greater stability came at the cost of lower accuracy in some original conditions.

We designed this study after observing the [midpoint rule’s failures](guard.md). The XMC2015 model and external validation files remain unchanged. These synthetic shifts change only the level of the observed mismatch rates. Independent testing on new chips and in new environments remains necessary.

## Changes to the rule

The midpoint rule compares the midpoint of the raw and corrected estimates with the absolute range of historical XMC2015 means. A shift can move a sample outside that range while leaving its error unchanged. We retain the [original automatic selector’s](correction.md) standard error (SE), interquartile range (IQR) and historical split checks, and replace the midpoint check with three tests.

Let n be the current chip count, x the mean, d the predicted error to subtract and b the historical mean error at the same stopping size. The corrected estimate is x − d.

1. **Observed range.** Skip if the proposed estimate falls below the sample minimum or above the maximum. Keep the raw mean when d is zero.
2. **Magnitude.** For a downward adjustment set G = maximum − mean. For an upward adjustment use G = mean − minimum. Skip if `|d| × √n > G`. For example, before lowering the mean, look for a large observation that might have pulled the mean up. With positive sample SD s, the condition is equivalent to `|d| / SE > G / s`.
3. **Conflict with historical error.** Skip when b from XMC2015 and d have opposite signs and `2|b| ≥ |d|`.

The last two tests are exploratory heuristics and cannot determine the direction or size of actual error. Skipping returns the raw mean. Decisions use no chip name, full reference, later scores or known shift amount.

### Why the decision stays the same

Adding δ to each observation shifts the mean, minimum and maximum by δ. Distances between them, SE and IQR remain fixed. The stopping size, prediction d and historical error b therefore stay fixed. The final estimate moves by δ. Any proposed value outside 0–100% also lies outside the observed score range, so the range test handles both cases.

The [implementation](../../src/relative.py) converts scores to integer units of 10⁻¹⁸ pp. For integer sum S and sum of squares Q, squared SE in the corresponding units is `(nQ − S²) / (n²(n−1))`. The threshold comparison uses integers on both sides, and the output reports the same decision. With a first score of 14.6% and all remaining scores at 5%, SE equals 0.4 pp at 24 chips. Adding 2 pp to all scores leaves that stopping point unchanged.

Invariance requires all shifted scores to stay within 0–100% and move by the same number of grid steps. Rounding individual scores, clipping, rescaling, changing a subset of chips or altering distribution shape can have different effects. A stopped sample alone cannot establish whether unseen extreme scores remain.

## Paired results

The table reports RMSE in pp for 50,000 trials per condition at target 0.4 pp and seed 20261216. The original automatic, midpoint and relative rules correspond to `puf.py correct`, `src/guard.py` and `src/relative.py`.

| Panel and reference | Shift (pp) | Raw | Original automatic | Midpoint | Relative | Midpoint decisions changed | Relative decisions changed |
|---|---:|---:|---:|---:|---:|---:|---:|
| TalTech P6, 9 | Original | 0.04742 | 0.37993 | 0.04742 | 0.04742 | — | — |
| TalTech P6, 9 | −2 | 0.04742 | 0.37993 | 0.37993 | 0.04742 | 46,958 | 0 |
| XMC2016, 9 | Original | 0.32020 | 0.23357 | 0.23179 | 0.25677 | — | — |
| XMC2016, 9 | +2 | 0.32020 | 0.23357 | 0.31001 | 0.25677 | 18,117 | 0 |
| XMC2016, 101 | +2 | 0.34365 | 0.24839 | 0.25249 | 0.24835 | 5,281 | 0 |
| STM32, 9 | +2 | 0.29174 | 0.29184 | 0.29182 | 0.29175 | 29 | 0 |

- **P6.** Of the 46,958 proposals from the original selector, the range check blocked 1,347 and the magnitude check blocked 45,611. With zero applications, RMSE matched the raw mean and the undefined harm rate is blank.
- **XMC2016, nine boots.** Among 47,092 proposals the rule prevented 8,579 harmful corrections and missed 7,851 helpful ones. Of 30,662 applications, 8,127 still increased error. On the original data the exceedance rate rose from 7.446% for the midpoint rule to 11.410% for the relative rule.
- **Four RF configurations.** The relative rule accepted 1, 2, 1 and 2 corrections, respectively, in 50,000 trials each. All six increased error. These configurations share the same 50 physical chips as P6.

For P6 shifted by −2 pp, the mean paired squared error of midpoint minus relative was +0.142102 pp², with a conditional Monte Carlo standard error of 0.000222 pp². For nine-boot XMC2016 shifted by +2 pp the values were +0.030177 and 0.000273 pp². These standard errors capture resampling uncertainty on fixed data only.

## Full comparison and limitations

We crossed eight panel and reference combinations with targets of 0.2, 0.3, 0.4 and 0.5 pp. Each comparison reused the original chips, position combinations and order. Candidate shifts were −3, −2, −1, −0.25, +0.25, +1, +2, +3 and +10 pp. We excluded a shift if any possible score would leave the valid range. Six shifts qualified for XMC2016 and STM32, and nine for TalTech.

| RMSE of relative rule vs midpoint | Lower | Tied | Higher |
|---|---:|---:|---:|
| 32 original conditions | 2 | 7 | 23 |
| 252 shifted conditions | 68 | 52 | 132 |
| Maximum RMSE for each of 32 conditions | 30 | 1 | 1 |

For each condition we took **each method’s own maximum RMSE** across the original and all permitted shifts. We added this measure after the study to capture large losses under shifts. At target 0.3 pp on STM32 the relative rule’s maximum RMSE was about 0.000012 pp higher. Comparisons used a tolerance of 10⁻¹² pp.

Across the original 32 conditions, the relative rule recorded 24 wins, 2 ties and 6 losses against the original automatic selector and 9 wins, 6 ties and 17 losses against the raw mean. Stability under mean shifts does not guarantee better accuracy.

The 12.6 million simulated pairs reuse the same records. The relative rule showed zero changes to stopping size, skip decision or reason. The largest discrepancy between input and estimate shifts was below 3.56 × 10⁻¹⁵ pp. The original automatic selector also kept its decisions under the tested shifts but failed to prevent overcorrection on P6.

### Cost of stricter checks

We evaluated [five alternatives](../../results/relative_alternatives.csv) on the same samples. `twice_se` skips corrections larger than twice SE. `median` requires a move closer to the median. `range_gap` and `range_conflict` pair the range test with the magnitude and historical error checks, respectively. `dominant_tail` adds a skip when the correction exceeds SE and the gap in the direction of the predicted error is shorter than the opposite gap.

The last alternative prevented all six RF harms but missed another 939 beneficial corrections on nine-boot XMC2016, increasing RMSE to 0.26025 pp. We compared rules while examining these same data. Their ranking on new hardware remains unknown.

## Run and verify

```sh
python3.12 -B -S src/relative.py --scores examples/taltech_p6_scores.json --reference 9
python3.12 -B -S src/relative.py --scores examples/xmc2016_scores.json --reference 101 --format json
python3.12 -B -S src/relative.py --all
python3.12 -B -S src/relative.py --peaks --all
python3.12 -B -S src/relative.py --shifts --all --format csv
python3.12 -B -S src/relative_study.py
python3.12 -B -S -m unittest discover -s tests -p test_relative.py -v
```

Use 24, 36 or 48 scores in measurement order in the [existing format](correction.md). Pass `--scores -` for standard input, `--reference` 9 or 101 and `--target-rmse` with a default of 0.4 pp. Omitting scores displays stored tables.

The [study script](../../src/relative_study.py) checks the original model hash, existing results and counts by stopping size. We also repeated eight original conditions with seed 731939. The [tests](../../tests/test_relative.py) cover threshold ties, separation from later observations and scoring references, shifts and comparison tables.

[Original data](../../results/relative.csv) · [Shifts](../../results/relative_shifts.csv) · [Maximum RMSE by condition](../../results/relative_peaks.csv) · [Second seed](../../results/relative_repeat.csv)
