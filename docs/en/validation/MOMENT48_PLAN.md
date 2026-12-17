# Reducing stopping bias and RMSE under a coverage floor

[Validation plans](README.md) · [Korean edition](../../ko/validation/MOMENT48_PLAN.md) · [Original protocol](../../../validation/MOMENT48_PLAN.md)

Before drawing new seeds, freeze the [center](../../../src/moment48_method.py), [calibration](../../../src/moment48_fit.py) and [coefficients](../../../src/moment48.json). In the pooled [024eaa8 results](../../../results/tail48/xmc.csv), take the 28 exact stops where adjusted absolute bias exceeded weighted. Keep the earlier 17, remaining 27, the 64 RMSE increases and the ten previous additional coverage failures fixed. Decompose historical MSE changes into variance and squared bias, and isolate inner and outer changes.

Compare weighted, adjusted (paired reference), adjusted with the random bit fluctuation set to zero, and the fitted deterministic center with 90% of the previous width. Compare refits excluding each entire year and each matching window across both years separately. These are sensitivity analyses. Training used historical reference means and stop outcomes from both XMC panels including additional windows. Prior exploration included all these frames. Neither new assignments nor refits establish external validity.

Measure absolute signed mean error and RMSE of the interval center per cell. Compare equal-cell averages in the 28 and all 72, count individual regressions and joint improvements, and report paired Monte Carlo errors for signed bias and MSE differences. Preserve the point estimate, stops, original acquisition masks, 160 draws per reserved board and maximum 48 boards. Compare the first 1,250 allocations per primary batch against fixed46.

Use [the previous allocation protocol](TAIL48_PLAN.md) with seeds 20290211 and 20290221, each with six batches of 200,000 per year, batches 0–5 for primary and 6–11 for additional windows. Show ordinary counts. Replace only the six 0.5 pp / 48-board stop cells by the first 90,000 accepted draws per seed (20290231 and 20290241 with year streams). Exclude conditional draws from overall, early and cost estimates.

Require observed pooled coverage of at least 95% in every primary overall (24), early (24), exact stop (72) and additional overall (56) cell. Count invalid intervals as misses. Separately show per-cell 95% Wilson lower limits, one-sided Bonferroni-adjusted Wilson lower limits across the 176 cells of each method, the prior 94.5–95.5% two-sided Wilson tolerance test, and seed sensitivity. High coverage can fail the earlier upper bound.
