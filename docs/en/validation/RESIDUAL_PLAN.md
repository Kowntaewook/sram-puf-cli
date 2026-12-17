# Residual error by stopping size and validation with fixed parameters

[Validation plans](README.md) · [Korean edition](../../ko/validation/RESIDUAL_PLAN.md) · [Original protocol](../../../validation/RESIDUAL_PLAN.md)

Development used both assignments (20270212 and 20270213) from the [previous results](../../../results/margin/conditions.csv). In each set of 328 family-holdout conditions track the two RMSE and four target exceedance-rate losses of `margin` against `shape`. Deduplicating across metrics and assignments leaves RF m4_a and m4_b at `sd_2` target 0.2, XMC2016 at `sd_0.5` targets 0.4 and 0.5 and `sd_0.75` target 0.5. All use the nine-read reference.

## Frozen candidate

Freeze the [decision code](../../../src/residual_adjustment.py) before new assignments. Preserve measurement stopping, observed-range checks and 101-read results. Use the target, scores and assignments available at stopping, previous decision and training reference. Exclude family, transformation, seed, evaluation truth and later scores. Thresholds and multipliers below were selected empirically on earlier data.

1. At 24 boards with `upper_limit` require standard error (SE) at least 90% of target and first-round rank probability at most 0.85. Withhold extra restoration if the maximum after dropping four values per side exceeds the median by more than 6 SE and the first-round group's median minus the other group's median is below 4 SE.
2. At 24 boards when initial `bound` or `supported` raised the mean, increase the upward shift by 25% if rank probability is at least 0.9, the median of the first-round group exceeds the other group's median by more than the training IQR and the first group's unbiased variance is less than one quarter of the other's.
3. At 36 or 48 boards require initial `late`, SE ≤ 0.2 percentage points (pp), upper deviation from the mean more than twice the lower deviation, IQR at least half the sample SD and rank probability below 0.75. Take the mean cube of scores standardized by sample SD, subtract 1.75, clip to [−1, 1], multiply by SE/4 and add to the estimate.

## Evaluation

- The primary question is whether mean RMSE and target exceedance rate across three families both fall against `margin` in the 328 synthetic conditions under the **fixed XMC2015 reference**. Repeat under family holdout. Run 20,000 trials per condition at 20270218 and confirmation 20270219. Report assignments separately. Never change rules after viewing results.
- Check whether XMC and TalTech retain both mean improvements over `shape` and STM32 holds steady in the holdout 328 and 300 excluding bimodality. Report recurrence of each of five development losses, regressions across all 328, bimodality, 28 originals on the primary assignment and four extra transformations on holdout assignments 20270220–23. Verify historical losses against `transfer` of 1/0 for the fixed 340 and 0/0 for eight P6 conditions and continued resolution of the nine STM32 and nine additional-distribution development losses against `compact` and `full`.
- Equally average condition RMSEs and rates of absolute error above target within each family, then families overall. Use tie tolerance 10⁻¹². Match assignments and stopping sizes. Compute Monte Carlo standard errors of differences with a 20-block jackknife grouping common trial indices.
- Separate individual ablations of the new actions from removing only `trim_excess` in the preceding method. Record squared-error differences and new and resolved exceedances by stopping size. Improvements at later stops cannot establish that underestimation at 24 boards has been resolved.
- Reassignment checks repeatability on the same chips. Rules developed with known answers require independent validation for generalization to new families.
