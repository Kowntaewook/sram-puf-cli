# Does correction work when variance and distribution shape change?

[Experiment reports](README.md) · [Korean edition](../ko/robust.md)

**The tail adjustment reduced RMSE in all 23 original conditions where the [relative rule](relative.md) had trailed the [midpoint rule](guard.md).** Against midpoint it won in eight XMC2016 conditions and one STM32 condition and tied in 14 RF conditions. Repeating these conditions with a different seed gave the same result.

Across 340 synthetic conditions it lost 12 times against the relative rule, **62 times against midpoint and 47 times against the raw mean**. Midpoint was particularly effective when we reduced the XMC2016 standard deviation or expanded its upper tail. We kept the previous methods available and released this estimator as a separate CLI.

## Accuracy on the original data

We used the same 50,000 samples per condition at target 0.4 percentage points (pp) and seed 20261216. Lower RMSE in pp is better. Exceedance is the share of trials with absolute error above 0.4 pp.

| Panel and reference | Raw | Midpoint | Relative | Tail | Exceedance, relative → tail |
|---|---:|---:|---:|---:|---:|
| XMC2016, 9 | 0.320198 | 0.231788 | 0.256773 | **0.211051** | 11.410% → 7.220% |
| XMC2016, 101 | 0.343650 | 0.247224 | 0.248349 | **0.118447** | 6.270% → 0.384% |
| STM32, 9 | 0.291737 | 0.291814 | 0.291753 | 0.291708 | 16.908% → 16.898% |
| TalTech P6, 9 | 0.047418 | 0.047418 | 0.047418 | 0.047418 | 0% → 0% |

- XMC2016 still stopped at 32.79 boards on average. Relative to the previous rule, RMSE fell by 17.8% against the nine-boot reference and 52.3% against 101 boots. Each board contributed three records to analysis under either scoring reference.
- On nine-boot XMC2016, when only the new method corrected, it improved on the raw mean in 8,709 trials and did worse in 3,873. Among all 40,918 applications, 9,625 increased absolute error. Average gains cannot guarantee individual gains.
- The rule skipped every correction at every original target for TalTech P6 and all four RF configurations. Avoiding harmful corrections accounts for the RF gains. The configurations share physical chips.
- Among 32 conditions, only STM32 at 0.2 pp trailed both relative and midpoint. Missing a single beneficial relative correction raised RMSE by about 0.0000033 pp. The loss did not recur in 50,000 trials with a second seed.

[Original 32 conditions](../../results/robust/original.csv) · [Second seed](../../results/robust/repeat.csv) · [Previous 23 losses](../../results/robust/recovery.csv)

## Distribution changes

Each cell gives **wins / ties / losses** in RMSE, with differences within 10⁻¹² pp counted as ties. Counts convey neither effect size nor statistical significance.

| Data | Conditions | vs relative | vs midpoint | vs raw |
|---|---:|---:|---:|---:|
| Original | 32 | 25 / 6 / 1 | 11 / 20 / 1 | 11 / 21 / 0 |
| Original, second seed | 32 | 27 / 5 / 0 | 11 / 21 / 0 | 11 / 21 / 0 |
| SD changes | 136 | 87 / 46 / 3 | 30 / 76 / 30 | 35 / 76 / 25 |
| Shape changes | 204 | 92 / 103 / 9 | 19 / 153 / 32 | 26 / 156 / 22 |

**Standard deviation.** For overall score mean μ, map each score x to `μ + a(x − μ)` with a = 0.5, 0.75, 1.05, 1.5 or 2. Variance scales by a² while mean and standardized shape stay fixed. All three losses against the relative rule occurred at 0.75. Only TalTech qualified at 1.5 and 2 because some XMC2016 and STM32 scores would become negative.

**Shape.** Apply the following transformations to standardized scores z, then restore the original mean and SD. Names describe the intended change. See the [distribution audit](../../results/robust/audit.csv) for realized skewness and kurtosis.

| Transform | Definition | Wins / ties / losses vs relative |
|---|---|---:|
| `light` · `heavy` | Raise absolute z to power 0.75 or 1.25 and restore its sign | 4 / 22 / 2 · 20 / 4 / 0 |
| `upper` · `lower` | Add or subtract 25% of the absolute value of z | 11 / 17 / 0 · 16 / 4 / 0 |
| `reverse` | Reverse the sign of z | 16 / 4 / 0 |
| `two_modes` | Use tanh(3z) to concentrate scores near both ends | 0 / 21 / 7 |
| `chip_light` · `chip_upper` | Transform chip means while retaining within-chip differences | 10 / 18 / 0 · 15 / 13 / 0 |

For each chip we used all 84 triples of nine positions. We recomputed the nine-position reference over the transformed combinations. For a linear rescaling of all original pairs, the 101-boot reference becomes `μ + a(original 101-boot reference − μ)`. The aggregates cannot recover arbitrary nonlinear transformations of all 101 boots. We excluded all eight shape experiments for that reference, including reflection.

At most two of three bit pairs can disagree, bounding the triple score at 0–200/3%. We excluded six scale and five shape transformations with scores outside the range, without clipping. Of 112 combinations including originals, 93 qualified. We have not established whether all valid-range synthetic scores could arise simultaneously from physical bit strings.

[Variance results](../../results/robust/variance.csv) · [Shape results](../../results/robust/shape.csv) · [Summary by comparator](../../results/robust/summary.csv)

## Rechecking losses with 200,000 additional trials per condition

After the main run we selected the one original and 12 synthetic losses against the relative rule. We added the largest losses against midpoint and the raw mean for original, scale and shape conditions. Deduplication left 16 conditions. We ran 200,000 trials each using seed 20261218, with the estimator and references fixed. These results are separate from the main tables.

Of the 12 synthetic losses, 9 persisted, 1 tied and 2 reversed. The largest remaining loss against relative was about 0.000159 pp on STM32 at SD × 0.75 and target 0.3 pp. Differences against midpoint or the raw mean were larger. Target and RMSE are in pp.

| Recheck, 9 positions | Target | Raw | Midpoint | Relative | Tail |
|---|---:|---:|---:|---:|---:|
| XMC2016, SD × 0.75 | 0.2 | 0.247274 | **0.117584** | 0.162707 | 0.162138 |
| XMC2016, expanded upper tail | 0.5 | 0.322378 | **0.206103** | 0.265101 | 0.250966 |
| STM32, SD × 0.75 | 0.3 | 0.218507 | **0.218338** | 0.218892 | 0.219051 |
| STM32, SD × 0.5 | 0.2 | 0.145671 | **0.145030** | 0.163125 | 0.150234 |
| RF_128x64_m2_b, reflected | 0.4 | **0.078372** | **0.078372** | 0.136311 | 0.085111 |

Two failure patterns stood out. On XMC2016 with an expanded upper tail, 58,536 of 154,140 corrections increased error relative to the raw mean. A historical adjustment can become inaccurate when the relationship between sample extremes and the population mean changes. On reflected RF scores, 11,189 of 16,806 applications allowed by the lower deviation and repeat agreement increased error. Similar scores for the same triple alone provide weak evidence for raising the mean. We left thresholds unchanged after examining these failures.

[All 16 conditions and selection reasons](../../results/robust/recheck.csv)

## How the tail adjustment works

The [estimator](../../src/tail_adjustment.py) replaces the correction formula and retains the stopping rule. Stop at 24 or 36 boards if SE is at most the target and always stop at 48. Inputs consist of scores observed by then, the requested reference and [constants from XMC2015](../../results/robust/calibration.json). The scoring truth, panel name and subsequent scores are unavailable to the rule.

1. Divide the sample interquartile range (IQR) by the historical XMC2015 IQR to obtain q. Keep the raw mean if q is zero or exceeds 1.5.
2. Normalize the distances from the median to the minimum and maximum by their respective historical lower and upper deviations to obtain L and U. Historical deviations are root mean square distances to the median below the 12.5th and above the 87.5th percentile of XMC2015 scores. Skip if both L and U are below `max(1, q)`.
3. Clamp scores to `Q1 − 1.5 IQR` and `Q3 + 1.5 IQR` and compute their mean W. Let g be the historical reference minus the analogous historical W. The candidate is `W + g × max(q, (L + U)/2)`. The approximate g values are 0.19282 pp for nine boots and 0.05436 pp for 101.
4. If U reaches the threshold, use the full candidate. If only L qualifies, weight the candidate by the repeat agreement ρ of boards assigned the same triple. Clamp `ρ / 0.26749` to [0, 1]. Zero skips correction and one uses the full candidate. Calculations use unrounded constants.
5. Add the weighted difference between the candidate and raw mean to the raw mean. Revert to the mean outside the observed range. The CLI reports the amount subtracted from the mean in `shift_pp` and the applied weight in `weight`.

For repeat agreement, clamp scores to [Q1 − IQR, Q3 + IQR] and subtract their overall mean. For B repeats of 12 triples, let A be the sum of squares of totals at corresponding positions, and D the sum of squared individual scores. Then `ρ = (A − D) / ((B − 1) D)`, taking ρ = 0 when D = 0. The historical reference divides the variance of triple means by the total variance of XMC2015 scores clamped by the same rule.

Adding 2 pp to every score across the original 3.2 million trials from two seeds preserved stopping sizes, decision reasons, adjustments and weights. The maximum discrepancy from a 2 pp shift in the final estimate was below 9 × 10⁻¹⁶ pp.

## Reproduction and scope

See the [fixed plan](validation/DISTRIBUTION_PLAN.md) and [commit](https://github.com/Kowntaewook/sram-puf-cli/commit/f885543893d2fb42d3dce09660eec63b079a9e66). This exploratory study followed earlier results and preliminary transformations. XMC2015 supplied the constants, but previously examined evaluation data influenced candidate choice. Generalization to new semiconductors remains unverified.

- Targets were 0.2, 0.3, 0.4 and 0.5 pp. Original data used 50,000 trials each with seeds 20261216 and 20261217. Synthetic transformations used 20261217 with 50,000 trials at 0.4 pp and 10,000 at other targets. The main run covered 10 million trials in 404 conditions, plus 3.2 million in 16 post hoc checks. These reuse data and assignments.
- Methods shared boards and triples within each trial. We recalculated stopping after every transformation. Floating-point and integer implementations agreed on stopping size throughout the main run.
- `*_minus_robust_mse_pp2` averages comparator squared error minus tail-adjusted squared error. Positive favors the tail adjustment. Original nine-boot XMC2016 at 0.4 pp gave 0.021390 pp² against relative, with `relative_mcse_pp2` of 0.000427 pp². This measures only resampling uncertainty on the same chips.
- `improved` and `harmed` compare absolute error with the raw mean. When only relative corrects, `prevented` and `missed` count avoided harms and missed gains. When only the tail rule corrects, `restored` and `new_harm` count gains and losses. The conditional harm rate is blank for zero applications.

Run from the repository root. Supply a JSON array of 24, 36 or 48 scores, entering `4` for 4%. Repeat the 12 triples of the [balanced design](../../src/boot.py) in the same order in every block. Scores alone cannot verify this order. Check `threshold_met` because the procedure stops at 48 even if the target remains unmet.

```sh
python3.12 -B -S src/robust.py --scores examples/xmc2016_scores.json --reference 101 --format json
python3.12 -B -S src/robust.py --view summary
python3.12 -B -S src/robust.py --view shape --all --format csv
python3.12 -B -S src/robust.py --view recheck
python3.12 -B -S src/robust_study.py
python3.12 -B -S -m unittest discover -s tests -p test_robust.py
```

Omitting scores in `robust.py` shows stored tables. `robust_study.py` checks locked file hashes and reproduction of the previous 32 conditions before rewriting the [result directory](../../results/robust/).
