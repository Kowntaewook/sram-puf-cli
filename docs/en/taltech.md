# Estimation error on 50 TalTech SRAM PUF chips

[Experiment reports](README.md) · [Korean edition](../ko/taltech.md)

**Automatic correction trained on XMC2015 increased error on TalTech P6.** In the primary analysis, RMSE rose from 0.0474 percentage points (pp) for the raw mean to 0.3799 pp for automatic selection. The raw mean was more accurate on this panel. The evidence does not support applying the original selection rule unchanged to new chips.

## Prespecified primary analysis

A [private repository commit](https://github.com/Kowntaewook/sram-puf-cli/commit/2c332e1c46d96bb6ea2b6c25814209f13c189cd9) fixed the [protocol](validation/TALTECH_PROTOCOL.md) and [model and code hashes, target, metrics and seed](../../validation/taltech.lock.json) after we reviewed the public description, file list and sizes and before we obtained the measurement files. We did not publicly preregister the study. We kept the model and thresholds fixed throughout the TalTech evaluation.

We chose P6 (`SRAM_1024x32_m16`) because it required no choice between replicas. The target was 0.4 pp. For every chip, we averaged the bit mismatch rates of the 36 pairs of records from power-ups 2 through 10. The equally weighted average of the 50 chip means was **5.907450%**. We used it only for scoring.

Each trial sampled 48 chips without replacement and assigned three records to each chip using a balanced design. The procedure checks whether SE is at most the target at 24 and 36 chips, with a cap of 48. All four methods use the same sample and stopping point. All 50,000 trials with seed 20261216 stopped at 24 chips.

| Estimator | RMSE (pp) | Absolute error above 0.4 pp |
|---|---:|---:|
| Raw mean | 0.0474 | 0.00% |
| Correction by stopping size | 0.1545 | 0.00% |
| Always linear | 0.3914 | 39.39% |
| Automatic selection | 0.3799 | 37.32% |

The primary metric averages raw squared error minus automatic squared error over paired trials. Its value of **−0.142102 pp²** indicates higher error after automatic selection. The conditional Monte Carlo standard error was 0.000222 pp² and reflects only repeated sampling from these 50 chips. Automatic RMSE fell below target while absolute error exceeded the target in 18,660 trials.

- The rule applied correction in 46,958 trials (93.916%). Every application increased absolute error relative to the raw mean.
- The SE check blocked 994 trials and the interquartile range (IQR) check blocked 2,048. Linear correction would have improved 0 of the 3,042 skipped trials.
- Removing only the IQR check gave an RMSE of 0.3875 pp. Using the XMC2015 historical mean alone gave an absolute error of 1.6859 pp.

## Post hoc diagnostics

We added these calculations to explain the primary result and left the model and evaluation criteria unchanged. The [diagnostic tests](../../tests/test_taltech.py) reproduce the numbers.

**Why did correction raise the estimate?** In the 46,958 corrected trials the raw mean exceeded the reference by an average signed error of just +0.001666 pp. The fixed nine-position model predicts that error as `−0.494110 + 1.762635 × SE` and subtracts the prediction. Across 50,000 trials all observed SEs fell in the first band, 0.0255–0.0892 pp. Predictions were negative throughout, so applying the rule raised the estimate by an average of **+0.387539 pp**. Matching historical SE and IQR ranges did not reproduce the direction or size of the historical bias.

**Why did every trial stop at 24?** The 50 × 84 possible chip scores for P6 range from 5.031331% to 6.899007%. For range width R, each score is within R/2 of the midrange. The sum of squared deviations about the sample mean is at most the sum about the midrange. For 24 chips, this bounds SE by `R / (2 × √23)`, about 0.194719 pp. Every assignment stops at the first checkpoint even at the strictest 0.2 pp target. We therefore cannot distinguish adaptive stopping from a fixed sample of 24 here.

## Secondary analyses and scope

| Configuration | Raw RMSE (pp) at target 0.4 pp | Automatic RMSE (pp) |
|---|---:|---:|
| RF_128x64_m2_a | 0.0774 | 0.3429 |
| RF_128x64_m2_b | 0.0786 | 0.3362 |
| RF_128x64_m4_a | 0.0804 | 0.3393 |
| RF_128x64_m4_b | 0.0814 | 0.3322 |

Automatic RMSE was higher in all 20 combinations of the five accepted configurations and targets of 0.2, 0.3, 0.4 and 0.5 pp. The memory configurations and trials share the same 50 physical chips. These results cannot establish performance on other manufacturing processes, first-boot effects, error against 101 boots or cost savings. Any model revised using these results requires separate data for independent validation.

[All conditions](../../results/taltech.csv) · [Results by decision reason, stopping size and SE band](../../results/taltech_conditions.csv)

## Processing and checks

We used the [TalTech public records](https://github.com/Centre-for-Hardware-Security/TALTECH-PUF/tree/73ad07da9b7459c562111cca17737d14a509f3ce) and the [paper by Z. U. Abideen et al.](https://doi.org/10.1109/MDAT.2023.3322621). We checked 4,950 required files for 11 configurations at nominal supply conditions. Following the [transfer format on page 3](https://arxiv.org/pdf/2308.06730#page=3), we removed three bits from each end of each 70-bit row. We inferred the active columns within the inner 64 bits from fixed zero padding. We took the nominal width from the left and checked that every remaining bit was zero.

- All 450 P6 files passed. Each power-up contributed 1,024 rows × 32 bits. An independent calculation agreed on all 1,800 pairwise mismatch counts across 50 chips. All four RF configurations passed.
- In 230 files from the other six SRAM configurations, we found four 140-bit rows and 279 rows with ones in the expected padding. Following the protocol, we excluded those configurations in full without splitting rows or replacing values. These format mismatches under our parsing rules imply no chip defect.
- At the aggregate level we checked that each chip’s mean over 36 pairs matched its mean over all 84 triples. The repository omits the original bit strings.

[Configuration checks](../../data/taltech/audit.csv) · [File-level exclusions](../../data/taltech/issues.csv) · [Pair mismatch counts](../../data/taltech/pairs.csv) · [Aggregate hashes](../../data/taltech/manifest.json)

## Reproduction

Run from the repository root. We checked the commands with the Python 3.12.2 standard library. The first two display stored results, the third reruns the study from aggregate data and updates the CSVs, and the last verifies the 50,000 primary trials and post hoc diagnostics.

```sh
python3.12 -B -S src/taltech.py
python3.12 -B -S src/taltech.py --all --format csv
python3.12 -B -S src/taltech.py --run
python3.12 -B -S -m unittest discover -s tests -p test_taltech.py -v
```

Reproduction from the original files requires Git and a network connection. These commands retrieve the pinned commit into `raw/taltech.git` and update the aggregates and evaluation results. Use `--prepare` in place of `--download` if you already have the original files.

```sh
python3.12 -B -S src/taltech.py --download --run
git diff --exit-code -- data/taltech/ results/taltech.csv results/taltech_conditions.csv
```

The [implementation](../../src/taltech.py) checks SHA-256 hashes for the plan and model files. The experiment stops if a locked file changes.
