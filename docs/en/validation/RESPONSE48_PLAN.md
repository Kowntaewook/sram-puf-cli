# XMC response to excessive correction at the final stop

[Plans](README.md) · [Korean](../../ko/validation/RESPONSE48_PLAN.md) · [Original plan](../../../validation/RESPONSE48_PLAN.md)

Freeze [response](../../../src/response48_method.py), [pilot fitting](../../../src/response48_fit.py) and [replay](../../../src/response48_study.py) before scoring. At 1e3cbce, shift increased both errors relative to variance in two of 176 complete cells. Decompose these paired changes into squared bias, increment variance and twice the covariance. Compare response with shift (primary) and variance on new assignments. Track the two cells, the earlier eight, eleven and two sets of four, 104 joint wins, 176 complete cells, 1,760 omissions, eight first-window cells and 1,872 additional cells. Report source gaps and regressions.

The exploratory fit uses the previous 93 terms and 19 added terms based on the size of the previous increment relative to the half-width. Retain 2,800 pilot rows per cell including reuse in rare cells. Keep the cap on the new increment at 15% of half-width, the fallback and the widths. No window or reference value enters prediction. Both years informed development. Omission checks refit the two base formulas only.

Retain the [sampling plan](SHIFT48_PLAN.md) with ordinary streams 20302911 and 20302921 and rare bases 20302931 and 20302941. Require unchanged paired cost from ordinary draws only, at most 48 chips, and 95% observed coverage in each pooled exact stop cell, 888 per stop. Treat invalid intervals as misses and report one-sided Wilson lower limits adjusted by the original families. New allocations reuse known chips.
