# Paired external estimates after 19 joint regressions

[Plans](README.md) · [Korean](../../ko/validation/RESPONSE48_EXTERNAL.md) · [Original plan](../../../validation/RESPONSE48_EXTERNAL.md)

At 1e3cbce identify the 19 pooled exact stop cells in which tilt_free had higher absolute bias and RMSE than partial. Record those keys and 111 prior wins from the historical ablation table. Decompose the historical MSE change into variance and squared bias and examine the upper20 change under both ordinary and equal stop weights.

Freeze [the fitted estimator](../../../src/response48_external.py), [its fit](../../../src/response48_pilot.py) and [evaluation](../../../src/response48_mixture.py) before drawing evaluation assignments. Compare response against tilt_free (primary), partial and a simple control subtracting 0.05 pp at 24 and 36 chips for targets 0.2 and 0.3. Preserve earlier costs and widths. Inference sees observed scores, the target and actual stop. Population size enters only the interval width. Only the historical inventory comparator needs manufacturer data.

Use all eight known mixtures and both windows in development. Per window and mixture, draw 16,000 ordinary pilots and 1,600 conditional samples per rare cell. The 126 terms include observed frequencies, spread and interactions with the stop and target. Penalize both errors, regressions on the 19, average errors by stop and mixture and ordinary RMSE. The coefficients and penalty choices are exploratory.

Keep the previous eight frames. Hold out three compositions of 325 chips from fitting. Remove 15 below 1% and five in [6%,9%), then five below 1% and 15 in [6%,9%), then ten in [1%,3%) and ten in [6%,9%). In each new check use scores from the first window for eligibility and remove the same IDs from both windows. Draw removals with seeds 20303320 through 20303322. All of these reuse previously studied chips.

Follow the [earlier plan](SHIFT48_ABLATION.md) with seeds 20303011 and 20303021 plus 20 times the zero-based composition index. Per stream and window use 50,000 ordinary draws and 3,000 independent conditional samples for each rare cell. Keep ordinary frequencies for costs and overall errors. Require at most 48 chips and 95% observed coverage in each of 192 original and 72 additional pooled stop cells. Count invalid intervals as misses. Report adjusted one-sided Wilson lower limits over 24 stop cells per composition. Report the original 19, upper20, new losses, ordinary results and separate holdout averages regardless of direction.
