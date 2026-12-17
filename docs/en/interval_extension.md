# Why family transfer and rare early stops miss 95% coverage

[Experiment reports](README.md) · [Korean edition](../ko/interval_extension.md)

On a known STM32 panel, separate calibration of rare stops increased coverage from 67.483% to 95.026% on the same early paths at 0.2 pp. Under family holdout, changing the training multiplier on the stopped scores still gave 0/28 passes. An independent audit of 288 pairs passed seven panels in a follow-up run using its own mean and additional measurements.

## Why did every family holdout fail?

Repeat both seeds from the [previous study](intervals.md), 20270311 and 20270321, 50,000 trials each. Compare counts, widths and errors per seed and pooled, overall, early, and at each stopping count. Train on two of XMC, STM32 and TalTech. The five TalTech configurations share 50 chips.

Transfer multiplied evaluation SE by the largest training-panel 95th percentile of absolute error divided by SE. XMC undercovered in four cells. The other 24 overcovered. The [multiplier diagnostics](../../results/interval_extension/diagnosis.csv) and [coverage](../../results/interval_extension/coverage.csv) below use 200,000 new assignments at 0.4 pp. Test ranks serve only for diagnosis after scoring.

| Family or configuration | Maximum training multiplier | Observed test 95th percentile | Point bias (pp) | Existing transfer coverage |
|---|---:|---:|---:|---:|
| XMC2016 | 1.951 | 4.072 | −0.2364 | 78.169% |
| STM32 | 2.762 | 1.672 | −0.0081 | 99.661% |
| TalTech P6 | 3.932 | 1.623 | −0.0018 | 99.996% |
| Four TalTech RF configurations | 3.932 | 1.841–1.955 | −0.0043–−0.0030 | 99.859–99.953% |

All 21,823 XMC2016 misses in the original 100,000 paths at 0.4 pp lay below the reference. Estimates were biased low, and small SE after early stopping understated error. Including XMC in training inflated the other panels' multipliers. Switching from maximum to median still passed 0/28. SE scaling alone did not absorb family differences.

## Rare STM32 stops with unchanged acquisition

At 0.2 pp, 71 of the original 100,000 paths stopped early. Hits were 26/31 at 24 and 26/40 at 36. Of 19 missed intervals, 18 lay too high. With only 36 and 48 calibration paths at these stops, the pooled half-width of 0.3251 pp was dominated by 48-board paths. It provided too little room below the estimate.

For the [new table](../../results/interval_extension/rare_fit.csv), resample boards without replacement and permute nine positions, keeping actual stops in each stratum. Of 320 million candidate paths, 100,583 stopped at 24 and 139,202 at 36. Mean calibration errors were +0.173 and +0.241 pp. Rank signed errors (estimate minus truth) in both 2.5% tails. Subtract the larger quantile for the lower endpoint and the smaller for the upper endpoint. At 36 the interval reaches 0.6499 pp below and 0.1870 pp above the estimate.

The [paired comparison](../../results/interval_extension/rare.csv) combines 238,523 early stops from two new runs at 0.2 pp, preserving the observed proportions of 24 and 36.

| Interval | Hits | Coverage | 95% Wilson interval | Mean width (pp) | Too low / too high |
|---|---:|---:|---:|---:|---:|
| Original pooled fallback | 160,962 | 67.483% | 67.295–67.671% | 0.650 | 1.141 / 31.376% |
| Absolute error by stop | 226,459 | 94.942% | 94.854–95.029% | 1.172 | 0.044 / 5.014% |
| Signed errors by stop | 226,659 | **95.026%** | **94.938–95.113%** | **0.896** | 2.470 / 2.504% |

Signed calibration gained 27.543 pp with paired SE 0.097 pp. Mean width grew by 0.246 pp relative to the old fallback but was 23.6% narrower than symmetric calibration. Estimates, RMSE and read counts stayed fixed. Each run gave 95.113% and 94.939% respectively. Applying the new rule to the original 71 raised hits from 52 to 68. The original 73.24% and new 67.48% use different denominators.

| Rare STM32 cell | New trials | Original coverage → signed | 95% Wilson bounds, signed | Decision |
|---|---:|---:|---:|---|
| 0.2 pp · 24 boards | 100,634 | 71.915 → 95.084% | 94.949–95.216% | Pass |
| 0.2 pp · 36 boards | 137,889 | 64.248 → 94.984% | 94.867–95.098% | Pass |
| 0.5 pp · 36 boards | 89,353 | 99.870 → 94.948% | 94.803–95.090% | Pass |
| 0.4 pp · 48 boards | 10,162 | 100 → 94.942% | 94.4986–95.3513% | Miss |
| 0.4 pp · 48 boards, further check | 41,211 | 100 → 94.909% | 94.693–95.117% | Pass |

We set the [follow-up conditions](validation/INTERVAL_RARE_CHECK.md) after the first miss. The last row is a [separate replay](../../results/interval_extension/precision.csv). Keep earlier intervals outside the four cells. In ordinary replay, both approaches passed 28/28 overall, 27/28 early and 37/43 stop-specific checks. At 0.2 pp, 151/157 early intervals covered the reference (Wilson 91.91–98.24%). Conditional sampling is reported separately.

## Without a known panel mean

Uniformly draw a board from the full frame and a pair from its 36 pairs. Repeat independently with replacement. Retain duplicates. Each draw targets the full nine-position mean. The independent audit assignment has the same distribution conditional on stopping. Excluding previously used boards or sampling only the remaining boards would break this argument.

Keep the original point and audit mean separate. The audit interval uses its own mean, dispersion, skewness and excess kurtosis. The [Cornish–Fisher approximation (10)](https://www.mdpi.com/2073-8994/16/11/1424) gives two quantiles for an asymmetric interval. The approximation offers no exact guarantee under severe nonnormality.

### Prespecified candidate and comparator

The [locked design](validation/INTERVAL_EXTENSION_PLAN.md) designated `adjusted_288` as primary. Its experimental second-order term adds `(2z²+1)(excess kurtosis−1.5×skewness²)/6` to reflect estimated skewness variability. XMC mean width fell from 0.6694 to 0.6394 pp, but coverage fell from 95.309% to 94.518% with lower Wilson bound 94.417%. The extra term was left out of the default.

| Evaluation sample | Method | Combined passes on two new runs | XMC2016 coverage |
|---|---|---:|---:|
| Stopped scores only | Maximum training multiplier | 0/28 | 78.169% |
| Stopped scores only | Median training multiplier | 0/28 | 77.400% |
| Stopped scores only | Normal holdout | 8/28 | 78.277% |
| 72 independent pairs | Standard Cornish–Fisher | 12/28 | 89.200% |
| 144 independent pairs | Standard Cornish–Fisher | 24/28 | 93.940% |
| 288 independent pairs | t | 24/28 | 92.557% |
| 288 independent pairs | Prespecified adjusted primary | 24/28 | 94.518% |
| 288 independent pairs | Standard Cornish–Fisher comparator | 28/28 | 95.309% |

Pass counts cover four targets. XMC values use 0.4 pp. Stopped-score transfer uses the same estimator across alternatives. The independent audit uses a separate mean and reuses the same pairs for every target, repeating its overall coverage.

### Separate confirmation after selection

After selecting `cf_288` we froze an [additional plan](validation/INTERVAL_AUDIT_CHECK.md). At 200,000 draws each, seeds 20270511 and 20270521 both passed 7/7 panels. [Combined results](../../results/interval_extension/audit.csv) follow.

| Panel | Coverage in 400,000 trials | 95% Wilson bounds | Mean width (pp) |
|---|---:|---:|---:|
| XMC2016 | 95.297% | 95.231–95.362% | 0.669 |
| STM32 | 94.998% | 94.930–95.065% | 0.430 |
| TalTech P6 | 94.955% | 94.886–95.022% | 0.076 |
| RF m2_a | 94.885% | 94.816–94.953% | 0.124 |
| RF m2_b | 94.935% | 94.866–95.002% | 0.127 |
| RF m4_a | 94.825% | 94.756–94.893% | 0.128 |
| RF m4_b | 94.889% | 94.820–94.956% | 0.130 |

The entire [Wilson interval](https://fingertips.phe.org.uk/static-reports/public-health-technical-guidance/Basic_statistics/Proportions.html) must lie inside 94.5–95.5%. Three panels were compatible with 95%, three slightly below and one above. This tests new assignments on known panels.

- Natural early paths passed 27/28 checks. STM32 at 0.2 pp had 300 paths with coverage 94.667% (91.513–96.691%). Of 43 exact-stop checks 38 passed. Five misses were XMC at 0.2 and 36 boards plus the four rare STM32 cells.
- Using only the count of rare STM32 stops to generate 238,523 independent audits gave 95.091%. This secondary calculation does not reuse the signed errors in the rare replay or add to ordinary pass counts.
- Monte Carlo uncertainty omits hardware acquisition, temperature, voltage, calibration refitting and simultaneous coverage across cells.

### Acquisition cost

With repeated requests included, 288 pairs require 576 records. For N boards and n draws, expected unique boards equal N[1−(1−1/N)ⁿ]. Expected distinct positions equal 9N[1−(1−2/(9N))ⁿ]. The [audit-only requirements](../../results/interval_extension/cost.csv) assume one read per distinct request and sequential reboots through the last requested XMC or TalTech cycle.

| Panel | Frame size | Distinct boards | Distinct board-position records | Reads or cycles |
|---|---:|---:|---:|---:|
| XMC2016 | 143 | 124.05 | 464.65 | 10,466.70 |
| STM32 | 84 | 81.33 | 403.47 | 403.47 |
| Each TalTech configuration | 50 | 49.85 | 325.24 | 477.93 |

Reuse overlapping records when billing. Earlier STM32 dates must be reserved upfront. This study cannot establish equivalent transfer within the 48-board limit while retaining the [earlier cost savings](efficiency.md).

## CLI and reproduction

The calculator uses the standard library. `--sample old_pooled` reconstructs the 71 paths. `--view rare` uses conditional sampling, `--view precision` shows additional checks and `--view audit` shows confirmation after selection. CSV and JSON output are available.

```sh
python3 src/interval_extension.py --view overview
python3 src/interval_extension.py --view diagnosis --target-rmse 0.4
python3 src/interval_extension.py --view early --sample old_pooled --chip STM32 --target-rmse 0.2
python3 src/interval_extension.py --view rare --target-rmse 0.2
python3 src/interval_extension.py --view precision
python3 src/interval_extension.py --view audit --method cf_288
python3 src/interval_extension.py --view audit-early --method cf_288 --sample rare
python3 src/interval_extension.py --view audit-stops --chip XMC2016 --target-rmse 0.2 --method cf_288
python3 src/interval_extension.py --view cost --size 288
python3 src/interval_extension.py --scores examples/residual_scores.json --chip XMC2016 --order 1 2 3 4 5 6 7 8 9
python3 src/interval_extension.py --schedule 143 --size 288 --seed 42 --format csv
```

- `--scores` takes board scores from [balanced triples](intervals.md) through the stated stop. `by_stop` is the original method. `absolute` and `directional` replace only the four rare cells.
- `--schedule` takes the frame size. Boards and positions start at one. The standard-library example generator differs from the study's NumPy PCG64 stream.
- Run `python3 src/interval_extension.py --pairs pairs.json` with 72, 144 or 288 ordered audit percentages (4 for 4%). The default is `cf`. Keep balanced board averages separate. Input values alone cannot establish uniform independent sampling. Constant samples produce no interval.
- Use Python 3.12, NumPy 1.26 and a C++17 compiler. The integer filter builds in a temporary directory. Recheck accepted stopping sizes on the original integer grid. Commands overwrite CSVs, accept worker counts and verify calibration hashes before evaluation.

```sh
python3.12 -BS src/rare_study.py 8
python3.12 -B src/interval_extension_study.py 8 --rare
python3.12 -B src/interval_extension_study.py 7
python3.12 -B src/rare_precision.py 6
python3.12 -B src/interval_audit_check.py 7
python3.12 -B -m unittest discover -s tests -p test_interval_extension.py -v
```
