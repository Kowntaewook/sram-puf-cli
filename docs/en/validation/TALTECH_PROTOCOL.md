# TalTech external validation protocol

[Validation plans](README.md) · [Korean edition](../../ko/validation/TALTECH_PROTOCOL.md) · [Original protocol](../../../validation/TALTECH_PROTOCOL.md)

We reviewed descriptions of the [measurement data](https://github.com/Centre-for-Hardware-Security/TALTECH-PUF/tree/73ad07da9b7459c562111cca17737d14a509f3ce) and [paper](https://arxiv.org/pdf/2308.06730#page=3), folder names and file sizes. Commit this plan and [fixed values and SHA-256 hashes](../../../validation/taltech.lock.json) separately before downloading or reading measurement files. This private repository analysis plan has no public preregistration.

## Fixed conditions

- Use the XMC2015 model and code at `3a2fc24bbd2dee47b7392143dd2c5d0826c8efb6` with Python 3.12.2. Prohibit training, coefficient tuning, resetting SE or IQR ranges and choosing corrections by chip name. Keep input conversion, execution and reporting code in separate files.
- The primary analysis is `SRAM_1024x32_m16` (P6) at target 0.4 percentage points (pp). Among 1024×32 configurations it requires no replica selection and has consistent file sizes. Treat six other SRAM and four RF configurations as secondary. For all 11 report sensitivity at existing targets 0.2, 0.3 and 0.5 pp. Never replace the primary result with another configuration or target.
- Experimental units are 50 physical chips in fixed numeric order from `chip1` to `chip50`. Memories on one chip do not count as independent chips. Use only default power conditions. Omit `out1` and fix the nine candidates as `out2` through `out10` in order. This study leaves first-boot effects and the 101-read mean untested.
- Compare corresponding positions within each chip and configuration. For each of the 50 chips average bit mismatch rates (%) across all 36 pairs from nine records, then average the 50 chip means for scoring. Generate 84 combinations per chip by averaging three pairwise mismatch rates for each triple. Reserve the full reference solely for scoring and exclude it from decision functions.
- Reset seed 20261216 for 50,000 trials per condition. Use existing `boot.draw` for sampling 48 chips without replacement, round permutation and balanced 12-board blocks, with `correction.evaluate` and `model_for(9, target)`. Match records and stops across methods. Stop at 24 or 36 boards when current standard error is at most target, with a cap of 48. Add no finite-population correction.

## Scoring and interpretation

The primary metric is the mean paired uncorrected squared error minus automatically selected squared error. Positive values indicate improvement and negative values deterioration. Report the difference with its conditional Monte Carlo standard error. If correction is withheld in every trial, report no evidence of improvement. Make no claims of statistical significance, equivalence or noninferiority.

Report RMSE and target exceedance rates for no correction, stopping-size correction, always-linear correction and automatic selection. Preserve application rate, deterioration rate among applications, missed improvement rate among withheld cases, withholding reasons, mean board count, results without the existing quartile check and prediction error from the historical mean alone. Leave zero-denominator rates undefined. Do not select models by secondary rankings. The 50,000 trials resample the same chips. The maximum of 48 boards covers 96% of the population. These results cannot establish device generalization, cost savings or key recovery rates.

## Input checks

- Verify paths and Git blob hashes at the frozen public commit. Exclude hidden files and special power-condition folders. Fix the denominator as depth × width in the memory name. Exclude transport start/end markers and fixed padding. Apply the same physical-data columns throughout each configuration. Check framing before computing results.
- Remove three bits from each end of the 70-bit frame described in the paper. Use valid columns only when uniquely identifiable from documentation or fixed format padding. Never choose unexplained columns by mismatch rate or remove unstable positions. Normalize only line breaks, empty lines and unambiguous separators. Keep rounds with identical values.
- For missing required records, duplicate paths, damaged frames, inconsistent address counts or widths, or ambiguous data, exclude the entire configuration and publish reasons without substitution or arbitrary truncation. If the primary configuration fails, state that no primary result was computed. Record additional format decisions and deviations separately.
- Keep raw SRAM dumps out of project commits. Retain aggregates, verification results and reproduction procedures.
