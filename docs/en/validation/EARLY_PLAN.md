# Correction at the first stopping point and evaluation on fixed sets

[Validation plans](README.md) · [Korean edition](../../ko/validation/EARLY_PLAN.md) · [Original protocol](../../../validation/EARLY_PLAN.md)

The baseline comprises [340 synthetic and 32 original conditions](../../../results/joint/main.csv) at [d32b9f2](https://github.com/Kowntaewook/sram-puf-cli/commit/d32b9f263b7c60022515cd54d6e8a66538608ef8). Earlier experiments and pilot calculations informed this exploratory study. Compute estimates at the same stop from assignments and scores alone, with no additional boards or reads.

## Fixed sets and criteria

- Freeze the 17 conditions where `joint` RMSE exceeds `midpoint` by more than 10⁻¹² percentage points (pp) and the 23 where the fraction of absolute errors above target is higher. Two overlap, yielding a union of 38. The earlier `exceed23` list shares 11 conditions with the current rate list.
- Retain the [previous 29](../../../results/joint/focus29.csv) as the original groups of 7 and 22. Three overlap with the current rate losses, giving a three-set union of 64. Key by panel, reference read count, transformation name and target. Keep lists fixed across seeds.
- The primary aim is to reduce both the 17 RMSE losses and the 23 rate losses against midpoint while preserving the RMSE advantage over midpoint in all previous 29. Track new losses outside the two sets and changes against the preceding method separately. An unchanged rate, including 0%, counts as a tie.
- Compare arithmetic means of condition-level RMSE and exceedance rates with equal weights. Against midpoint and the preceding method compute paired differences in squared error and exceedance indicators and their Monte Carlo standard errors. Normalize branch losses by all trials in the condition. Paths recur across conditions. Repetitions do not add new chips.

## Comparison design

The [revised formula](../../../src/early_adjustment.py) covers nine-read data with assignments stopping at 24 boards. Adjust the base estimate for narrow distributions. For the additional shift consider agreement of prespecified position and rank, separation of the two groups, tail lengths and dispersion. Retain strong upper correction, withholding outside the observed range, 36- and 48-board stops, the 101-read case and the scores-only method without assignments. Include a control changing only the base estimate while retaining the previous additional shift.

Pilots on baseline conditions examined central weighting, round correction and standard-error caps, replaying the fixed 64 first. Run the final additional seeds and new transformations only after freezing the candidate and this plan.

1. Recompute 1,768 conditions under matching assignments, including previous original and synthetic distributions, additional seeds and transformations. Check against the baseline tables.
2. Repeat the same 372 conditions at 20261226 with 50,000 trials each for the fixed 64 and 10,000 each otherwise.
3. At 20261227 transform each nine-read score `x` around mean `μ` as `x + a |x − μ|`, then restore the mean and scale SD to `b` times its original value. Use `a` of −0.2, 0.175 and 0.35 and `b` of 0.9 and 1.1. Log reasons and exclude combinations outside [0, 200/3]. Run each eligible combination for 10,000 trials per target across four targets. This again reuses the same chips.
