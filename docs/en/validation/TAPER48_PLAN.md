# XMC width and three external loss groups

[Plans](README.md) · [Korean](../../ko/validation/TAPER48_PLAN.md) · [Original plan](../../../validation/TAPER48_PLAN.md)

Baseline 4a50080. Estimate the finite-panel mean of chip mismatch scores. Keep the schedule, observed inputs, reservations, stopping tests and invoices fixed. No new chips are implied. Count invalid intervals as misses. The primary coverage criterion is at least 95% observed in **every pooled exact-stop cell**. Also report separate stream minima, one-sided multiplicity-adjusted Wilson bounds, equal-cell coverage and width, mean absolute signed bias and mean RMSE. Natural stopping and equal-stop means are distinct.

## XMC

Keep joint with 40% increment. Compare it with the same point and 94% of its half-width, chosen from the historical margin above 95%. Do not change the radius used to calculate the point. Include response as an earlier control. Use the fixed seeds in taper48_study, all four previous strata, both years, ordinary and conditional 0.5/48 assignments. Test 2,664 pooled exact stops and compare cost with fixed46 and joint.

## AuthentiMem

Before fitting, lock three disjoint sets from pooled, exact-stop cells in results/joint48/external.csv. Retain the previous group names even though unseen has now been inspected.

- loss13 covers known cases losing both metrics to stable.
- loss7 covers unseen cases losing both to stable.
- loss11 covers the intersection of the old loss15 and both metrics worse than partial.

Use only the eight known compositions for pilot fitting and width calibration, with separate random streams. Include a rollback control at target/stop 0.4/36 and 0.3/24. Keep all 15 previous compositions. Also test two new removals of 20 chips, selected from the first window only and shared across windows. Remove 12/6/2 and 2/6/12 from [0,1), [1,3) and [6,9) using default_rng(20408111 + index), zero-based. The method must not use removal labels, manufacturer, truth, or population band counts at prediction time. Report regressions, including those outside the original groups. Lock external coefficients, widths and evaluation seeds separately before scoring.
