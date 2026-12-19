# External error correction and interval calibration

[Plans](README.md) · [Korean](../../ko/validation/TAPER48_EXTERNAL.md) · [Original plan](../../../validation/TAPER48_EXTERNAL.md)

Apply the historical sets and evaluation criteria in TAPER48_PLAN.md. Fit only on the first eight known compositions. Keep the new challenge removals and the seven previously inspected additional compositions out of fitting and width calibration.

For each target and stop use 90 terms based on observed scores and reached triples. Blend two penalized residual fits 70/30 and apply 80% of the increment to joint. Tuning included other features and loss weights on the same development draws. In a separate calibration stream take the maximum empirical 97.5th percentile of absolute error across the 16 development frames, rounded upward to 0.01 percentage points. Use the frozen table in results/taper48/parameters.csv. Compare partial, tilt_free, stable, joint, rollback, joint at the new width, the new point at the old width and both changes together.

Use two assignment streams starting at 20403011 and 20403021 with a step of 20 per composition, 50,000 ordinary assignments per window and stream plus 3,000 independently conditioned assignments per rare cell and stream. Match measured observations across estimators. Count loss13 and loss7 against stable and loss11 against partial as well as all three against joint. Separate individual changes, group means, per-stop and naturally weighted estimates. Test all 408 pooled exact-stop cells, including 48 in the two challenge compositions. No claim of new hardware or universal coverage.
