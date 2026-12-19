# XMC checks after eight joint regressions

[Plans](README.md) · [Korean](../../ko/validation/SHIFT48_PLAN.md) · [Original plan](../../../validation/SHIFT48_PLAN.md)

Freeze [the correction](../../../src/shift48_method.py), [pilot fit](../../../src/shift48_fit.py) and [paired replay](../../../src/shift48_study.py) before evaluation. Compare shift against variance (primary) and strata using the [previous plan](VARIANCE48_PLAN.md). Ordinary seeds are 20301811 and 20301821, with rare streams based on 20301831 and 20301841. Attribute costs using ordinary frequencies only. Hold the sampling schedule, fallback and half-width fixed.

Identify the eight new joint losses and 94 joint wins using the complete variance versus strata results at 7a27400. Decompose the historical losses into squared bias, increment variance and twice the covariance. Measure absolute bias and RMSE again on the same assignments across estimators. Report changes on the eight, previous eleven and two sets of four, the 94 wins, all 176 complete cells, 1,760 omissions, eight first-window and 1,872 additional cells. Report source gaps and regressions.

Use the same 93 terms, pilot moments with 2,800 rows per cell, penalties on the eight, earlier losses, joint regressions and source gaps. The pilot compares uncapped changes. Clip the live increment at 15% of the previous half-width. Both years informed development. Only the two base candidates are refitted for the omission checks.

Require at most 48 chips, identical paired costs and at least 95% observed coverage in every pooled exact stop cell (888 each at 24, 36 and 48). Count invalid intervals as misses and report one-sided Wilson limits adjusted within each original family. These are new random allocations of existing panels.
