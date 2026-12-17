# Correction based on the shape of the sample at stopping

[Validation plans](README.md) · [Korean edition](../../ko/validation/SHAPE_PLAN.md) · [Original protocol](../../../validation/SHAPE_PLAN.md)

Use the [condition-level scores](../../../results/route/conditions.csv) at 257c227. Exploration used the table's `fresh` run and earlier assignments. Freeze the [new rule](../../../src/shape_adjustment.py) before examining separate seeds and never reselect on those results.

## Comparators and fixed lists

- Among 32 synthetic STM32 conditions in the family holdout at 20270131, freeze the seven where `route` RMSE exceeded `compact` and four with higher exceedance rates. Two overlap, leaving nine. Separately freeze one condition from additional distributions at 20270202 and eight from atan at 20270203 where `route` RMSE exceeded the six-rule `full` estimator. All use nine reads. Keep dataset type, panel, transformation and target fixed.
- Replay branch contributions to squared error and new and resolved exceedances in fixed conditions. Reproduce earlier tables first. Track the fixed eight P6 conditions at 20270128, historical counts of 1/0 losses against `transfer` across 340 synthetic conditions and previous bimodal results.
- Compare `route`, `full`, `compact` and `transfer` with common parameters and the uncorrected mean. For holdout exclude XMC, STM32 or TalTech in turn and reestimate four parameters from the other two families. The fixed CLI uses XMC2015.

## Candidate selection and evaluation

- Recheck three `route` actions only at 24-board stops with nine-read assignments. Cancel omission of first-round correction if at least three scores lie in the upper quarter of the range. Under weak concentration at both ends, withhold the midrange shift if the midrange exceeds the mean by less than 1.25 standard errors.
- For the tail fallback candidate, check concentration at both ends and spread when first-round rank is below 0.7. For samples with the middle half spanning less than one fifth of the full range, adjust the estimate using lower count, ordering of median and sample mean and the gap to the trimmed mean. Recheck the target margin when the lower count is two. Counts, ranks and shifts are empirical criteria compared on previous data. Exclude chip names, scoring truth and future scores. Preserve stopping and range checks.
- Run 20,000 trials each for 328 primary synthetic and 28 original conditions at 20270204, 156 asymmetric at 20270205, 144 additional distributions at 20270206 and 28 atan at 20270207. At 20270208 also test sign-preserving powers 0.9 and 1.1 on absolute standardized scores, restoring mean and SD. Exclude panels outside 0–200/3.
- Primary metrics are mean RMSE and mean exceedance rate against `route` on the 300 synthetic new holdout conditions excluding `two_modes`. Separate originals, asymmetry and new power transforms. Across 328 synthetic conditions report preservation of both metrics against `full` and changes against `route` for each family. Publish gains among 28 bimodal conditions and remaining and new losses.
- Weight conditions equally within families, then weight families equally. Count only strict exceedances. Use tie tolerance 10⁻¹². A 20-block jackknife grouping common trial indices captures sampling variation only. Existing families informed design, leaving independent validation on unknown chips open.
