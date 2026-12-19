# Plan for composition holdouts and 36-chip losses

[Korean edition](../../ko/validation/SHRINK48_PLAN.md) · [Original](../../../validation/SHRINK48_PLAN.md) · [Report](../shrink48.md)

Use ad61f5c as the baseline. Fix the nine cells at 0.2 pp and 36 chips in the previous loss35 set where select still loses on both errors against taper. Diagnose the signed shift, variance and covariance terms. Compare with taper, margin and select using paired allocations. Report equal-cell mean absolute bias and mean RMSE separately for the nine, previous 408 and 504, two new compositions and natural stops. Count regressions too.

Use only the original eight development compositions for fitting. Compare leave-one-composition-out refits of the last stage on the original pilots and on new assignments. Exclude both windows from both pilot batches for the omitted composition. Keep base models fixed. Compare refit and full models on identical fresh rows to measure sensitivity. These are overlapping chip sets and the earlier results informed the design. This does not establish transfer to new hardware.

Keep XMC unchanged, including the point, width and costs. No extra reads, at most 48 chips, unchanged stopping, external offsets and widths. Require empirical coverage of at least 95% for each pooled exact-stop cell. Check two streams and multiplicity-adjusted Wilson lower bounds over 2,664 XMC and 552 external cells separately from natural-stop averages. Check the 192 external refit cells separately.

Seeds are in shrink48_study.py and shrink48_design.py. On each recorded external window and composition use 50,000 ordinary assignments per stream and 3,000 independent conditional draws per stream at each of five rare stops. Only ordinary draws contribute to natural rates and costs. Remove 1/10/9 or 10/9/1 chips from the same three first-window bands as in select48, using seeds 20709101 and 20709102 and matching the second window. Unscored draws can be prepared early. Freeze the external policy before new external scoring. No reference values, composition names, chip IDs or window IDs in the deployed adjustment.
