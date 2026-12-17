# Coverage of 95% intervals after early stopping

[Validation plans](README.md) · [Korean edition](../../ko/validation/INTERVAL_PLAN.md) · [Original protocol](../../../validation/INTERVAL_PLAN.md)

The existing implementation returned a mean and standard error without defining a 95% confidence interval. Keep the point estimates and assignments from [study 3](../efficiency.md) and measure how often intervals from repeated assignments contain each finite panel's nine-read mean. Freeze this plan after generating interval calibration data and before both evaluation assignments.

## Data and assignments

- Evaluate XMC2016, STM32, TalTech SRAM P6 and four RF panels at targets 0.2, 0.3, 0.4 and 0.5 percentage points (pp). The primary target is 0.4 pp. Score against the equally weighted mean across pairs of nine rounds and all boards. Keep this separate from the full 101-read mean.
- Reproduce assignment 20270225 to check stopping sizes, RMSE and exceedance rates. Reserve 100,000 trials at 20270301 for interval calibration. Validate with 50,000 each at 20270311 and 20270321. Each trial draws 48 boards without replacement. Compare intervals using the same permutation of nine positions and the same board order. Check each target at 24, 36 and 48 boards, forcing the final stop.
- The primary point estimator uses the existing three-rule correction trained on fixed XMC2015 data. Also check the variant excluding first-round reinforcement. The STM32 fixed independent assignment selected under study 3's default costs uses an uncorrected mean and separate calibration quantiles. Other read-skipping plans retain the same estimates and intervals.
- For controls compute raw-mean intervals at 24, 36 and 48 boards in every trial regardless of stopping. Weight each fixed size's unconditional coverage by its observed stop frequency and compare with adaptive coverage. This diagnoses differences associated with stop selection under the same size mix.

## Candidate 95% intervals

1. Compute raw mean ± 1.96 SE and a t interval with n−1 degrees of freedom. Use the corrected estimate with the same raw-score standard error as the main comparator. Also examine an approximate interval with normal critical value raised to `Φ⁻¹(1−0.05/6)` for three looks.
2. Within each panel, estimator and target, sort absolute calibration errors and take rank `ceil(0.95(m+1))` as half-width for `m` calibration trials. Compare pooling all stops and stratifying by stopping size. Below 1,000 cases per size, substitute the pooled half-width and report substitution counts. Use of known panel truth restricts these results to reassignments of that panel.
3. For family transfer exclude the entire evaluation family from point-estimator parameter calculation and interval calibration. Apply the same parameters from the other two families to both training and evaluation panels. For each training panel take the 95th percentile of absolute error divided by `max(SE, 10⁻¹² pp)`. Multiply the largest percentile by the same scale in the evaluation sample. Compare with the same held-out point estimate ± 1.96 SE. Treat all five TalTech panels as one family.
4. Include both endpoints. Never clip widths arbitrarily. Hold stopping sizes, actual reads and point estimates fixed across intervals.

## Criteria and reporting

- Report coverage for every panel and target overall, before 48 boards and separately by stops at 24, 36 and 48. Compute fractions entirely below and above the reference, mean width, point-estimate bias and RMSE, paired coverage changes and Monte Carlo standard errors. Omit unobserved stops and flag fewer than 1,000 validation cases as rare.
- Classify undercoverage when the 95% Wilson interval for coverage lies below 95%, overcoverage when above and compatibility with 95% when overlapping. Compatibility alone does not establish equality. The separate practical criterion requires the full Wilson interval within 94.5–95.5%. The ±0.5 pp tolerance is specific to this comparison. Report separate and pooled results from both new assignments.
- All quantities reflect reassignment uncertainty conditional on the frozen calibration table. They give no simultaneous guarantee across targets and families, guarantee at arbitrary stopping times, generalization to new families or estimate of physical-environment uncertainty. Never pool conditions sharing data as independent repetitions.
