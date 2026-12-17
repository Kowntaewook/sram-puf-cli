# Follow-up by stopping count and temperature pair

[Validation plans](README.md) · [Korean edition](../../ko/validation/PRECISION48_FOLLOWUP.md) · [Original protocol](../../../validation/PRECISION48_FOLLOWUP.md)

The [first plan](PRECISION48_PLAN.md) passed the pooled XMC2016 overall and early criteria. Its primary design passed six of twelve exact stopping checks and transferred poorly to 2015. The UNO design passed on four observed grids with some zero-variance trials and failed under a rank swap. Preserve these results. This second comparison is exploratory after examining these outcomes and pilots with different numbers of bit draws and duplicate exclusion.

Freeze [the rules](../../../src/precision48_design.py). Repeat the first plan with seeds 20280611 and 20280621, 500,000 XMC allocations per seed and year and 300,000 UNO allocations per seed and grid. Use the same two-sided Wilson criterion, references, invalid handling and acquisition accounting. Keep the 48-board cap. Publish both seeds and pooled counts. Treat the reversed year and swapped ranks as sensitivity checks.

Compare lean with stable512, stable40 and staged on each year. The staged design uses 512 comparisons per board at the first stop (24) and 40 after continuation (36 or 48). Use the same first 40 comparisons when nesting samples. The audit prefix size and nine-record reservation depend only on the target. Check whether staged increases exact-stop passes while maintaining the overall and early passes and reducing width versus lean. This conditional procedure requires an observed stop before computing the audit. No lookup by target or stop of fitted quantiles.

Compare sample3, full3, cold2 and distinct on UNO. In distinct, sample the second of the 21 eligible pairs without replacement on each of the five replicated boards. A single draw has variance (20/21)S² and a two-draw mean has variance (19/42)S² for finite pair variance S² with divisor 20. Replace the factor 10 − k/2 by 10 × 20/21 − k/2 in the first plan. Keep the same critical value. Check coverage, width, invalid count and distinct records. No guarantee for faults at arbitrary ranks.
