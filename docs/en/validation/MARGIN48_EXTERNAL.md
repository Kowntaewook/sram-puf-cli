# External estimates and asymmetric interval calibration

[Plans](README.md) · [Korean](../../ko/validation/MARGIN48_EXTERNAL.md) · [Original plan](../../../validation/MARGIN48_EXTERNAL.md)

Use the preselected groups and compositions in MARGIN48_PLAN.md. The paired outcomes of 110 contrasts (47 against joint and taper, eight against partial and taper) use two-sided normal Monte Carlo intervals with a family correction over three moments per contrast. Keep all 456 exact stops including every regression. Compute a separate one-sided lower bound over 3,120 pooled exact stops for each method applicable to both panels. Use unrounded comparisons.

Freeze the correction and interval table in results/margin48/parameters.csv. Estimate the extra step on the eight development compositions, with the old loss labels and the four variance-sensitive cells identified from the previous report. Variants and offsets were explored in the pilot. Use a separate calibration draw for width, choosing among 25 midpoint shifts at the 97.5th percentile across the 16 development frames. Compare a symmetric interval calibrated on the same predictions, rollback in the four risk cells, changing the point only and changing the interval only.

For each of two streams, use 50,000 ordinary assignments per window and composition. Retain their stopping frequencies for the ordinary comparison. Replace only the five rare exact-stop strata by 3,000 independent conditional assignments each. Seeds and the two extra compositions are in margin48_draw.py. Conditional allocations were generated without model scores before the freeze. No width or point selection using the evaluation outputs. No acquisition changes.
