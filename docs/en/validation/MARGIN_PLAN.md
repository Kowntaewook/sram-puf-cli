# Reducing residual error by family

[Validation plans](README.md) · [Korean edition](../../ko/validation/MARGIN_PLAN.md) · [Original protocol](../../../validation/MARGIN_PLAN.md)

Development used [previous results](../../../results/shape/conditions.csv) and earlier assignments. Freeze the [decision function](../../../src/margin_adjustment.py) before running new seeds. Keep thresholds and metrics unchanged after validation.

## Hypotheses and decisions

1. Compare unbiased sample variances of the eight scores including the first round and the other 16. If the first group's variance is lower, withhold `upper_support` restoration and return to `route`. For bimodal XMC2016 at target 0.5 percentage points (pp), check exceedances against `route` and new high and low exceedances due to restoration. Track gains on the previous extra distribution `s1.75_tanh4` too.
2. In `upper`, trimming the top and subtracting a positive correction lowers the estimate. If the first-round group's rank probability is at least 0.75 and the amount restored above the trimmed mean is less than half a standard error (SE), reduce downward correction by the shortfall. Cap the result at the original sample mean. Check at 24, 36 and 48 boards.
3. At 24 boards consider initial `shape` or `weak` with no final extra adjustment. Require sample SD below training IQR, rank probability below 0.75 and SE at least 75% of target. Subtract half the positive part of the sample mean minus the mean trimmed by one sixth per side minus SE. Repeat the final check for every target.
4. Keep the existing nine-read balanced assignments, stopping points, observed-range checks and 101-read results. Exclude family name, transformation name, seed, full mean and future scores from decisions. Use the existing holdout or fixed XMC2015 training reference. The three actions are mutually exclusive.

## Comparisons and success criteria

- The primary evaluation is a family holdout at new assignment 20270212. Exclude one of XMC, STM32 and TalTech and compute the four parameters from the other two. Across both 300 conditions excluding bimodality and 328 including it, check whether mean RMSE and mean target exceedance rate both fall against `shape` for XMC and TalTech and both hold up for STM32. Recheck all 328 holdout conditions at 20270213. Use 20,000 trials per condition throughout.
- Weight conditions equally within families and families equally overall. Require absolute error strictly above target for exceedance. Use tie tolerance 10⁻¹². Estimate Monte Carlo standard errors of differences with a 20-block jackknife grouping common trial indices. The 300 and 328 overlap and are reported separately.
- Alongside means report condition-level gains and losses, new and resolved exceedances, and the TalTech SRAM and four RF panels. Compare with `shape`, `route`, `full` and no correction. Separate branch contributions to squared error and exceedances. Include an XMC control always omitting first-round restoration.
- Also report 28 originals and the fixed XMC2015 reference at 20270212. Check holdouts for asymmetry, additional distributions, atan and power transforms at 20270214–17 respectively. Reproduce the previous primary assignment 20270204, 100,000 XMC bimodal trials, the development assignments of the previous 18 fixed losses, the historical fixed 340 and eight P6 conditions at 20270128. Separately check preservation of the historical RMSE/rate loss counts against `transfer` of 1/0 for 340 and 0/0 for P6, and resolution of the 18 development losses.
- Validation reassigns previously examined families and synthetic transformations. Generalization to new physical devices or independent chips remains untested.
