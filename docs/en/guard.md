# Why correction failed on TalTech and when to skip it

[Experiment reports](README.md) · [Korean edition](../ko/guard.md)

**The original model treated similar score dispersion as evidence of similar bias.** Under comparable conditions the XMC2015 mean was low, while the TalTech P6 mean was already close to its reference. Adding the XMC2015 adjustment increased error on P6.

The new CLI checks whether correction could help for any reference value in the historical range. At a target of 0.4 percentage points (pp), it skipped all corrections on P6 and recovered the accuracy of the raw mean. This benefit disappeared when we shifted the mean level. We designed and compared the rule after seeing the [external evaluation](taltech.md). Independent validation requires new data.

## 1. Diagnosing the failure

Let x be the observed mean, μ the full reference used for scoring, and e = x − μ the actual error. The model predicts signed error d and subtracts it from x. A negative d raises the estimate.

We resampled power-ups 2–10 of the 50 P6 chips 50,000 times at target 0.4 pp. The [original experiment](taltech.md) established that every possible assignment stops at 24 chips. This panel cannot reveal bias from selecting between different stopping times.

- In the 46,958 corrected trials, mean actual error was **+0.001666 pp**. Subtracting an average prediction of −0.387539 pp raised the estimate.
- The direction was wrong in 23,823 trials. In the other 23,135, the correction moved in the right direction but exceeded twice the actual error magnitude and made the estimate worse.
- For the nine-position reference, linear fits of actual error against standard error (SE) gave slope 1.763 and intercept −0.494 pp on XMC2015, and slope 1.796 and intercept −0.107 pp on P6. The slopes had the same sign, yet predicted error at low SE differed. The P6 fit serves only as a retrospective diagnostic.

### Does the difference persist at similar score dispersion?

We selected XMC2015 and P6 trials that stopped at 24 and received correction. We formed joint bins of SE and interquartile range (IQR), retaining bins with at least 20 trials in each dataset. We weighted both datasets by **the same P6 bin frequencies**. All measurements except counts are in pp.

| SE / IQR bin widths | P6 trials | XMC2015 mean error | P6 mean error | Amount subtracted on XMC2015 | Amount subtracted on P6 |
|---|---:|---:|---:|---:|---:|
| 0.005 / 0.05 | 31,287 | −0.1828 | +0.0073 | −0.3808 | −0.3816 |
| 0.010 / 0.10 | 43,019 | −0.1804 | +0.0034 | −0.3836 | −0.3856 |
| 0.020 / 0.20 | 46,945 | −0.1842 | +0.0017 | −0.3818 | −0.3875 |

The middle row includes 2,904 of 33,761 XMC2015 trials. In these bins, the original model overestimated even the training data’s mean bias magnitude. Actual bias was smaller still on P6. This comparison explains the statistical failure but cannot identify a manufacturing or circuit cause.

[Failure types and regressions](../../results/guard_diagnostics.csv) · [Bin counts and weighted means](../../results/guard_overlap.csv)

## 2. Additional rule for skipping correction

Keep all skips from the [original selector](correction.md). Check the following conditions only when it proposes a correction.

1. Use the original five XMC2015 SE bands. In each band, find the minimum L and maximum U of stopped means over the same 10,000 draws used to set the historical ranges. For the 101-boot reference, add the historical difference between the 101- and nine-boot means, approximately −0.138466 pp, once to both endpoints.
2. Compute the midpoint m = x − d/2 between x and x − d. The reduction in squared error is **e² − (e − d)² = 2d(m − μ)**.
3. For a downward adjustment (d > 0), skip when m ≤ L. For an upward adjustment (d < 0), skip when m ≥ U. In either case no value in the range would be closer after correction, though equality can give a tie. Keep the raw mean for d = 0.

For the [first P6 sample](../../examples/taltech_p6_scores.json), the proposal raises 5.9291% to 6.3046%. The midpoint is 6.1169% and the historical range is 3.6034–4.3346%. Since raising the estimate would help only if the reference exceeded 6.1169%, the rule skips correction.

**The historical range of sample means gives no confidence interval for a new chip’s true value.** The P6 reference of 5.9075% itself falls outside this range. This heuristic blocks moves with limited historical support. Even when a favorable value exists in the range, improvement is uncertain. The rule uses no chip name, full evaluation mean or scores after stopping.

[Empirical ranges by band](../../results/guard_bounds.csv) · [Decision code](../../src/guard.py)

## 3. Paired comparison with the original methods

The table reports RMSE in pp for target 0.4 pp, seed 20261216 and 50,000 trials per condition. Among newly skipped trials, avoided harms count corrections that increased absolute error relative to the raw mean. Missed gains count those that reduced it.

| Panel and reference | Raw | Original automatic | Midpoint | Harms avoided | Gains missed | Remaining harms |
|---|---:|---:|---:|---:|---:|---:|
| TalTech P6, 9 | 0.047418 | 0.379934 | 0.047418 | 46,958 | 0 | 0 |
| XMC2016, 9 | 0.320198 | 0.233568 | 0.231788 | 574 | 0 | 16,132 |
| XMC2016, 101 | 0.343650 | 0.248388 | 0.247224 | 245 | 0 | 9,367 |
| STM32, 9 | 0.291737 | 0.291840 | 0.291814 | 17 | 0 | 71 |

- On P6 the share of absolute errors above 0.4 pp fell from 37.32% to 0%. MSE fell by 0.142102 pp² against the original selector, with a conditional Monte Carlo standard error of 0.000222 pp² on this panel. With no applications the conditional harm rate is undefined.
- The rule also skipped all corrections in the four TalTech RF configurations, forgoing 226, 278, 234 and 259 beneficial corrections, respectively. These configurations share the 50 P6 chips.
- On XMC2016 with nine boots, 16,132 of 46,518 applications still increased error. At target 0.2 pp with 101 boots, the rule missed 525 beneficial corrections.
- Across 32 conditions, RMSE improved in 31 and tied in 1 relative to the original automatic selector. **Against the raw mean, there were 10 wins, 20 ties and 2 losses.** STM32 lost at targets 0.4 and 0.5 pp. The conditions share data and samples, so these counts cannot estimate the success rate across independent experiments.

### Alternatives and counterexamples

All five rules below skipped every P6 correction at target 0.4 pp. They behaved differently for the XMC2016 nine-boot reference.

| Extra condition for skipping correction | XMC2016 RMSE (pp) | Harms avoided | Gains missed |
|---|---:|---:|---:|
| Magnitude exceeds 2 × SE | 0.27557 | 2 | 6,861 |
| Raw mean outside global historical range | 0.23511 | 1 | 172 |
| Raw mean outside the range for its SE band | 0.25189 | 331 | 2,181 |
| Already outside that range and moving farther away | 0.23249 | 331 | 0 |
| Midpoint of raw and corrected means | 0.23179 | 574 | 0 |

SE differs from the realized error magnitude of a single trial. The midpoint rule allows a move toward the range from outside it if improvement remains possible. Comparing alternatives while inspecting these results may favor the selected rule.

Changing only the seed to 731939 again blocked all 46,821 proposed P6 corrections. However, **subtracting 2 pp from every P6 score and its reference** preserved the raw and original corrected errors while reducing additional skips to zero. RMSE returned to 0.379934 pp. Adding 2 pp to the nine-boot XMC2016 panel blocked 17,245 helpful corrections and raised RMSE to 0.310014 pp. These synthetic shifts expose the rule’s dependence on the absolute mean level.

[Full results](../../results/guard.csv) · [Four alternatives](../../results/guard_alternatives.csv) · [Second seed and mean shifts](../../results/guard_stress.csv)

## 4. Reproduction

Run from the repository root with the Python 3.12.2 standard library. The scripts check the original model and [validation protocol](validation/TALTECH_PROTOCOL.md) hashes and save new results in separate files.

```sh
python3.12 -B -S src/guard.py --scores examples/taltech_p6_scores.json --reference 9
python3.12 -B -S src/guard.py --scores examples/xmc2016_scores.json --reference 101 --format json
python3.12 -B -S src/guard.py --all --format csv
python3.12 -B -S src/guard_study.py
python3.12 -B -S -m unittest discover -s tests -p test_guard.py -v
```

Use 24, 36 or 48 scores in measurement order as in the [original input format](correction.md). Use `--scores -` for standard input and specify `--reference` as 9 or 101. The default `--target-rmse` is 0.4 pp. Omitting scores displays stored summaries. The [study script](../../src/guard_study.py) first checks raw and automatic RMSE, target exceedance rates and application counts against the two existing result tables.
