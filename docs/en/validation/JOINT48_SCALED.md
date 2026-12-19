# Confirm a reduced XMC increment on new assignments

[Plans](README.md) · [Korean](../../ko/validation/JOINT48_SCALED.md) · [Original plan](../../../validation/JOINT48_SCALED.md)

The [initial comparison](../../../results/joint48/summary.csv) improved both errors in all three targeted cells and their 30 omissions, but six complete cells regressed together. Mean RMSE rose slightly for loss8 and loss11. For multiplier a apply the change in signed bias linearly and the change in variance as a times twice the covariance plus a squared times the increment variance.

The retrospective grid 0.25, 0.40, 0.50, 0.60, 0.75 and 1.00 leaves zero joint regressions at the first two settings in complete cells. Freeze the larger of those two, 0.40, for the [live increment](../../../src/joint48_method.py) and [replay](../../../src/joint48_study.py) before new draws. Do not refit the correction. Preserve both runs. Compare joint at weight 0.40 with response and shift using the [same criteria and historical groups](JOINT48_PLAN.md). Also track the six new losses. Use ordinary seeds 20304611 and 20304621 and conditional bases 20304631 and 20304641. Estimate coverage directly from fresh sampled intervals. Prior weights were chosen after inspection. These panels are reused.
