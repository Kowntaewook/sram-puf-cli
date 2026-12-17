# How often do 95% intervals cover after stopping?

[Experiment reports](README.md) · [Korean edition](../ko/intervals.md)

For early XMC2016 stops at a target of 0.4 pp, a normal interval around the existing estimate covered the reference 88.85% of the time. Calibrating the width separately at each stop raised this to 94.95% using the known mean of the same panel. Transferring widths from other families gave 69.37% early coverage.

The 95% target refers to repeated sampling and stopping. The reference is fixed. Interval widths for an estimate are in percentage points (pp). Wilson endpoints for the observed coverage rate are percentages.

## Design

1. Keep the [cost study](efficiency.md)'s mismatch scores, corrections, SE threshold and checks at 24, 36 and 48 boards. The original implementation supplied no confidence interval. Compare the three-rule estimate ± 1.96 raw SE and intervals on the raw mean.
2. Equally weight 36 pairs on every board for the nine-position reference. XMC2016 uses 2, 14, 26, 39, 51, 64, 76, 89 and 101. STM32 uses nine dates and TalTech positions 2–10. This differs from the 101-position study. No new hardware was measured.
3. Draw 48 boards without replacement. Use balanced triples in blocks of 12 under a common permutation. Stop at the first check with raw SE ≤ target, or at 48. `early` combines 24 and 36. Individual estimates use only observed scores.
4. We [rechecked](../../results/intervals/replay.csv) stopping frequencies, RMSE and exceedance at seed 20270225. Counts `n24`, `n36` and `n48` refer to the adaptive reference in every row. See `plan` in the [cost selection](../../results/intervals/cost.csv) for fixed sizes.
5. Use 100,000 draws at seed 20270301 to set half-widths. We then [locked the plan and calibration](https://github.com/Kowntaewook/sram-puf-cli/commit/d7aa492da1a6893a293e146f4495e6a40c795870). Evaluate 50,000 draws per panel for each of 20270311 and 20270321. Reuse assignments across methods and targets 0.5, 0.4, 0.3 and 0.2 pp. The 28 cells are dependent. Five TalTech configurations share the same 50 chips.

## Early paths at 0.4 pp

Width measures the distance between endpoints. P6 denotes `SRAM_1024x32_m16`. RF names omit `RF_128x64_`.

| Panel | Early stops | Existing estimate ± 1.96 SE | Pooled calibration | By stop | 95% Wilson bounds by stop | Mean width, original → by stop (pp) |
|---|---:|---:|---:|---:|---:|---:|
| XMC2016 | 71,244 | 88.851% | 92.941% | 94.948% | 94.785–95.107% | 0.968 → 0.634 |
| STM32 | 99,998 | 97.598% | 95.127% | 95.127% | 94.992–95.259% | 1.343 → 1.098 |
| TalTech P6 | 100,000 | 97.982% | 95.250% | 95.250% | 95.116–95.380% | 0.234 → 0.186 |
| RF m2_a | 100,000 | 95.926% | 95.098% | 95.098% | 94.962–95.230% | 0.342 → 0.295 |
| RF m2_b | 100,000 | 96.062% | 94.891% | 94.891% | 94.753–95.026% | 0.356 → 0.295 |
| RF m4_a | 100,000 | 95.035% | 94.914% | 94.914% | 94.776–95.048% | 0.349 → 0.299 |
| RF m4_b | 100,000 | 95.289% | 94.917% | 94.917% | 94.779–95.051% | 0.359 → 0.306 |

XMC2016 hits rose from 63,301 to 67,645, with 5,227 gains and 883 losses on paired paths. Coverage improved by 6.097 pp with Monte Carlo SE 0.107 pp. Average width fell 34.5% with identical estimates and measurements. All TalTech runs stopped at 24, preventing a meaningful comparison of pooled and stop-specific calibration.

### What overall coverage hides

The XMC2016 [stop-specific results](../../results/intervals/stops.csv) at 0.4 pp show pooled calibration reaching 94.969% overall, 91.075% at 24 and nearly 100% at 36 and 48.

| Stop | Count | Original normal interval | Pooled | By stop | 95% Wilson bounds by stop | Mean width by stop (pp) |
|---|---:|---:|---:|---:|---:|---:|
| 24 boards | 56,334 | 85.900% | 91.075% | 94.978% | 94.795–95.155% | 0.733 |
| 36 boards | 14,910 | 100% | 99.993% | 94.836% | 94.469–95.180% | 0.259 |
| 48 boards | 28,756 | 100% | 99.993% | 94.958% | 94.699–95.205% | 0.203 |
| Overall | 100,000 | 92.057% | 94.969% | 94.951% | 94.814–95.085% | 0.510 |

Point RMSE fell from 0.1761 through 0.0673 to 0.0521 pp as sample size rose, but normal widths grew from 0.872 through 1.329 to 1.549 pp. Small SE at an early stop could coexist with large error. Stop-specific calibration widened the pooled interval at 24 and narrowed it later. All 5.022% misses at 24 were below the reference. Equal tail probabilities are not assured.

## Testing the coverage target

Classify a result as below 95% when the upper endpoint of the [95% Wilson bounds](https://fingertips.phe.org.uk/static-reports/public-health-technical-guidance/Basic_statistics/Proportions.html) is below 95%, above when the lower endpoint exceeds 95%, and compatible otherwise. Compatibility cannot establish exact equality. The [plan](validation/INTERVAL_PLAN.md) requires the entire Wilson interval inside 94.5–95.5%. XMC2016 at 36 is compatible but misses because of its 94.469% lower bound. P6 slightly overcovers but passes.

| Method | Overall passes of 28 | Early passes of 28 | Stop-specific passes of 43 | Overall below / compatible / above | Overall coverage range |
|---|---:|---:|---:|---:|---:|
| Raw normal | 8 | 8 | 8 | 4 / 0 / 24 | 73.296–99.548% |
| Raw t | 0 | 0 | 0 | 4 / 0 / 24 | 74.082–99.623% |
| Existing estimate, normal | 8 | 8 | 8 | 4 / 4 / 20 | 91.945–99.659% |
| Three looks | 0 | 0 | 0 | 4 / 0 / 24 | 93.969–99.943% |
| Same panel, pooled | 28 | 22 | 22 | 0 / 23 / 5 | 94.891–95.250% |
| Same panel, by stop | 28 | 27 | 34 | 0 / 23 / 5 | 94.891–95.250% |
| Without first gain, normal | 8 | 8 | 8 | 4 / 4 / 20 | 91.635–99.659% |
| Without first gain, by stop | 28 | 27 | 34 | 0 / 23 / 5 | 94.891–95.250% |
| Family holdout, normal | 8 | 8 | 8 | 4 / 4 / 20 | 77.242–99.652% |
| Family holdout, transferred multiplier | 0 | 0 | 0 | 4 / 0 / 24 | 77.053–99.995% |

- Combining two evaluation seeds, 34 of 43 observed stop-specific cells passed. Separately, 2 were below, 34 compatible and 7 above 95%. The two sets of 34 differ. By-stop calibration passed 24 then 28 overall and 23 then 26 early checks per seed. All four P6 targets shared the first run's upper endpoint of 95.563%.
- **STM32 at 0.2 pp.** Of 100,000 paths, 99,929 reached 48. Overall coverage was 95.048%. Among 71 early stops, hits fell from 56 (78.873%) to 52 (73.239%, Wilson 61.946–82.147%). Calibration had just 36 and 48 observations at 24 and 36 boards. Both used the pooled fallback. At 0.4 pp the 48-board subset had 2/2 hits with a lower endpoint of 34.238%.
- Family holdouts also change the training reference for the point estimate. Comparing intervals around the same held-out estimates at 0.4 pp gives XMC2016 78.286% → 78.177%, STM32 97.590% → 99.693% and P6 97.993% → 99.995%. Transferred multipliers failed in both directions. The same families rotate through the holdout.

### Separating sample size and stopping

The [fixed-size control](../../results/intervals/fixed.csv) computes raw means at all three sizes on every path. Weight their unconditional coverages by the observed stopping frequencies and compare against the [adaptive mean](../../results/intervals/selection.csv). The SE includes covariance between stop proportions and hits within trials.

| Target 0.4 pp | Fixed 24 | Fixed 36 | Fixed 48 | Weighted fixed | Adaptive | Difference ± SE (pp) |
|---|---:|---:|---:|---:|---:|---:|
| XMC2016 | 74.942% | 84.301% | 88.028% | 80.100% | 74.931% | −5.169 ± 0.051 |
| STM32 | 97.124% | 98.653% | 99.560% | 97.522% | 97.224% | −0.298 ± 0.017 |

Even the weighted XMC2016 control missed 95%. Data-dependent stopping cost another 5.169 pp. Raw SE may miss the effects of shared permutations and sampling without replacement. This contrast cannot attribute individual causes or establish causality for corrected estimates.

### Preserving the cost design

For STM32 30 × 3 independent, the raw mean ± 1.96 SE gave 97.691%. Calibrating this fixed design yielded 94.986% (94.849–95.120%) and reduced mean width from 1.293 to 1.053 pp. Calibrate 26 × 5 at 0.5 and 44 × 3 at 0.3 separately. Read skipping preserves adaptive estimates. In the [cost results](../../results/intervals/cost.csv) see `by_stop` for the change under `skip`. The comparator for `residual_z` is `raw_z`.

## Calculation and limitations

- `raw_z` and `raw_t` center on the raw mean and multiply sample SD divided by √n by 1.96 or the two-sided t critical value at n−1 degrees of freedom. `residual_z` adds the normal interval to the [existing estimate](residual.md). `three_look` uses Φ⁻¹(1−0.05/6). This cannot repair invalid normal approximations at individual checks.
- `pooled` and `by_stop` use the same XMC2015-trained estimate. Order the m absolute errors per panel and target and take rank ⌈0.95(m+1)⌉ as half-width, adapting the [rank rule of Angelopoulos and Bates](https://arxiv.org/abs/2107.07511). Split by stopping size for `by_stop`, falling back to the pooled width below 1,000 calibration paths. `reduced_z` and `reduced_stop` omit first-position gain.
- `holdout_z` and `transfer` derive the point reference from the other two families and apply it to the training panels too. Use 1.96 SE for the former. For the latter, rank absolute errors divided by max(SE, 10⁻¹² pp) within each training panel. Apply the largest multiplier to the test scale. [Training multipliers](../../results/intervals/sources.csv) and the [calibration table](../../results/intervals/calibration.csv) record trials per training panel.
- Include endpoints without clipping. Wilson intervals condition on the frozen rule and table. They omit retraining uncertainty, new hardware, environment, aging and multiplicity. Simultaneous coverage at all times, as studied by [Howard et al. (2021)](https://arxiv.org/abs/1810.08240), is a separate question.

## CLI and replication

Run at the repository root. Defaults pool both evaluation runs. Use `--sample fresh` or `--sample confirm` to separate them. `--view overview` summarizes [all trials](../../results/intervals/coverage.csv). Other target-specific views default to 0.4 pp.

```sh
python3 src/intervals.py --view overview
python3 src/intervals.py --view coverage --chip XMC2016 --sample fresh
python3 src/intervals.py --view early --chip STM32 --target-rmse 0.2
python3 src/intervals.py --view stops --chip XMC2016 --method by_stop
python3 src/intervals.py --view fixed --chip XMC2016
python3 src/intervals.py --view selection --format csv
python3 src/intervals.py --view cost --chip STM32 --format json
python3 src/intervals.py --scores examples/residual_scores.json --chip XMC2016 --order 1 2 3 4 5 6 7 8 9 --method by_stop
```

Default coverage, early and stop tables show six methods. Use `--method` to filter, or JSON and CSV for full output. `sample=pooled` combines evaluation runs. `method=pooled` combines stopping counts during calibration.

For balanced designs, supply 24, 36 or 48 ordered scores as percentages (4 for 4%), the nine-position permutation with `--order` and the calibration panel with `--chip`. The example demonstrates input format. Independent designs require separate handling.

`estimate_low_pct` and `estimate_high_pct` count intervals entirely below and above target. `width_pp` is mean full width. `gained` and `lost` count discordant hits relative to `against`. `delta_pp` and `paired_mcse_pp` give the difference and its Monte Carlo SE. `fallback` counts pooled substitutions. `sparse` flags fewer than 1,000 evaluation paths. Empty strata are omitted.

Rebuilding overwrites CSV files. Numbers specify workers. Evaluation verifies code, plan and calibration hashes.

```sh
python3.12 -BS src/interval_study.py 7
python3.12 -BS src/interval_report.py 7
python3.12 -BS -m unittest discover -s tests -p test_intervals.py -v
```
