# Composition sensitivity without fixed historical frequencies

[Plans](README.md) · [Korean](../../ko/validation/SHIFT48_MIXTURE.md) · [Original plan](../../../validation/SHIFT48_MIXTURE.md)

Freeze [mix](../../../src/shift48_external.py), [its pilot](../../../src/shift48_pilot.py) and [replay](../../../src/shift48_mixture.py) before scoring. Compare with partial at 7a27400 on the [same budget](VARIANCE48_MIXTURE.md). Preserve the previous width. The point is also the interval midpoint. It uses the preassigned chip averages, reached continuation scores and measurement plan. Constrain it to the observed score range. Population size only enters the finite population correction for interval width. Manufacturer counts are exclusive to the adaptive comparator.

Develop on original, thin_low and thin_high, using both windows. Fit 16 regression terms from 24,000 ordinary draws and 1,500 conditional draws per rare cell in each window and composition. Penalize ordinary and conditional bias separately. The fit precedes clipping. The model can retain panel-specific information through its coefficients.

Check those three compositions on new assignments and four additional removals of 20 distinct chips each. Use the first window for eligibility and delete the same chips in both windows. Remove at random from all chips, below 1%, from 1% through less than 3%, or from 6% through less than 9%. Keep all four checks out of fitting. These are internal stresses on the same chips.

In that order, use seeds 20301911 and 20301921 plus 20 times the zero-based composition index. Per stream, use 50,000 ordinary allocations per window and 3,000 independent conditional draws per rare cell. Count invalid intervals as misses. Require at most 48 devices and 95% empirical coverage in each of 168 pooled exact stop cells. Report one-sided Wilson lower limits adjusted within each composition over 24 cells.

Report paired cost, absolute bias, RMSE and width separately for ordinary frequencies (eight cells), equal stop weights (24 cells) and each stop. Compare both error metrics for each composition, especially thin_low. Report any losses even if the aggregate improves.
