# Reducing XMC variance after three joint regressions

[Plans](README.md) · [Korean](../../ko/validation/JOINT48_PLAN.md) · [Original plan](../../../validation/JOINT48_PLAN.md)

Use efddc2a to define the three complete cells with higher absolute bias and RMSE for response than shift, and the 95 previous joint gains. Decompose paired MSE changes into changes in squared bias, increment variance and twice the covariance. Report the historical half-increment control using paired moments.

Freeze the [joint correction](../../../src/joint48_method.py), [fit](../../../src/joint48_fit.py) and [replay](../../../src/joint48_study.py). Fit 133 candidate terms using 2,800 historical pilot rows per cell with reuse in rare cells. The exploratory selection uses both years and previous outcomes. Include the most recent change divided by half-width and its interactions. Penalize excess variance in the three cells, older losses, joint regressions and gaps. Limit the additional adjustment to 15% of the previous half-width. Keep the fallback and shared profile rules.

Follow the [previous plan](RESPONSE48_PLAN.md) with ordinary streams 20304011 and 20304021 and conditional bases 20304031 and 20304041. Compare joint with response (primary) and shift using the same allocations. Report the three losses and 95 gains, earlier 2, 8, 11 and two sets of 4, all 176 complete, 1,760 omission, 8 first-window and 1,872 supplementary cells. Refit only the base candidates for omissions. Report new losses, source gaps, and conservative adjusted bounds.

Require 95% observed coverage in each pooled stop cell (888 per stop), a maximum of 48 chips and unchanged paired widths and costs. Costs use ordinary draws only. Invalid intervals count as misses. The experiment reuses known chips.
