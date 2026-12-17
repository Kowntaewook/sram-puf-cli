# Transfer and stopping under the existing acquisition budget

[Validation plans](README.md) · [Korean edition](../../ko/validation/TRANSFER48_PLAN.md) · [Original protocol](../../../validation/TRANSFER48_PLAN.md)

This is a follow-up to the [precision study](PRECISION48_FOLLOWUP.md). Prior failures and development simulations on both years and the UNO grids informed the [new rules](../../../src/transfer48_method.py). The coefficients are empirical. No reference, panel identity or panel-specific calibration table is available to the live estimator. Fix this version before new draws. The target remains the average of 36 pair percentages on all boards. Count invalid intervals as failures. A pass requires the full 95% Wilson interval on simulated coverage inside [94.5%, 95.5%]. Report pointwise results and failures, including overcoverage.

## XMC

Use both original no-first frames and the unchanged balanced triple stopping design at 0.5, 0.4, 0.3 and 0.2 pp. Keep the original point estimator, audit sizes 24/24/30/36 and nine-record reservations. The candidate uses 640 draws at 24 and 48, 256 at 36 and the common stop-dependent shift and scale in the code. Compare staged, stable512, the changed draw count alone, center adjustment and the complete method on paired paths. Report overall, early and all twelve exact stopping counts per year. Compare unweighted mean widths against staged and stable512 and check for added acquisition cost and any union above 48. Price the same XMC2016 resource model, including fixed46 as a cost reference.

Use seeds 20280911 and 20280921, four independent 250,000-allocation batches per seed. For XMC2015 at 0.5 pp and 48 boards the primary conditional check uses separate rejection sampling with 12 million proposals per seed (20280931 and 20280941). Keep the ordinary subset visible and do not add the conditional draws to the overall or early counts. Also stress the unchanged model on all three windows sharing no positions with no-first (04, 08, 11) per year with 200,000 allocations per seed and window. These are temporal checks on the same boards.

## UNO

Use 500,000 plans per seed (20280911 and 20280921) on the original ten boards, three additional temperature grids and the paired label/record permutation. Measure separately a swap of the unusual board's second record with every other rank while keeping labels fixed. Include the harsher global score-only 2/7 swap with stale labels. Avoid any diagnostic index in selection. Charge unique board-level records including screening. Aim for at most 47.5 on average and below the prior 2.067 pp original width. Prices of computation and changing temperature are unknown.

Compare distinct as previously indexed, sorting by measured temperature alone and the new schedule. Sort records with their metadata. Read two cold positions on ten boards and a third on the three highest differences. Complete the board with the largest difference per rank gap. Uniformly choose five of the other nine boards, draw two distinct warm pairs per board and subtract the centered rank-gap control with coefficient 0.8. Use the two-component variance estimate and the upward-rounded Welch degrees of freedom in the frozen code. Selection precedes all randomized requests. Five boards receive two draws even if a prior screening record is reused.
