# Minimizing cost while preserving accuracy

[Validation plans](README.md) · [Korean edition](../../ko/validation/EFFICIENCY_PLAN.md) · [Original protocol](../../../validation/EFFICIENCY_PLAN.md)

Use the 28 original nine-read conditions from the [previous residual study](../residual.md). Freeze this plan after candidate selection using assignment 20270218 and before running new assignments. Measurements and purchases are simulated.

## Comparators

- Reserve the full mean over all nine positions of each board panel for scoring. XMC2016 uses boots 2, 14, 26, 39, 51, 64, 76, 89 and 101. STM32 uses the nine published dates and TalTech uses records 2–10. The full mean never determines a measurement stop.
- The primary comparator is `residual` with the fixed XMC2015 reference at a target of 0.4 percentage points (pp). Also check targets 0.2, 0.3 and 0.5 pp, the variant excluding first-round reinforcement and family-holdout training parameters. Require **each of the four comparisons** from two training references × two corrections to pass. A gain in one family cannot offset a loss in another.
- Reproduce the previous stopping sizes and both metrics in 20,000 development trials. Pair by board order. Reevaluate with 50,000 trials per condition at each new seed 20270225 and 20270226. This reuses existing chips.

## Candidates and selection

1. Existing adaptive stopping analyzes three records per board under balanced 12-board blocks, checking standard error at 24, 36 and 48 boards. Compare `skip`, which boots each XMC board only through its last assigned position and reads remaining STM32 blocks on the last date only if needed. Identical scores and stops produce identical results on every trial.
2. For XMC2016 and STM32, where pricing is available, also test the other three stopping targets with the same algorithm. Score against the original target. Evaluate 521 fixed designs with 2–9 reads per board, at most 144 analyzed records and common, independent or balanced assignments. Average all assigned pair scores within each board and weight board means equally. Omit the existing correction specific to three reads.
3. Exclude fixed designs whose theoretical finite-population RMSE exceeds the lowest RMSE among the four development comparators. Simulate remaining candidates in the same board order. Draw additional boards without replacement from the remaining population. Independent assignments choose `k` distinct rounds per board.
4. For both RMSE and exceedance rate require candidate minus baseline plus twice the paired Monte Carlo standard error to be at most 10⁻¹². Exceedance requires absolute error strictly above the original target. Use the delta method for RMSE differences and paired new and resolved events for rate differences. This conservative rule addresses reassignment noise. It provides no confidence guarantee for multiple comparisons or new families.
5. Freeze the lowest mean bill per scenario among passing candidates in the [selection table](../../../results/efficiency/selection.csv). Break ties in favor of `skip`, then by name. Count savings only if all four comparisons pass again and costs fall on both new assignments. Publish failed candidates and revert on failure to the prespecified `skip` with the same estimates. Never reselect using validation data.

## Cost scenarios

Use the [existing KRW model](../cost.md) and [inputs](../../../cost_inputs.json). Sum purchases, operator involvement, setup, equipment and fixed costs, then round up to whole won on each trial. Exclude extra computing costs for record analysis.

- XMC uses sequential purchases and 101 boots per board as baseline. For shortened schedules perform every boot in sequence through the board's last assigned index. Compute total boots and setup days allowing 24 hours per day, completing each board within one day and preserving order. Assume shortening leaves other boards' distributions unchanged.
- STM32 cannot add boards for dates already past. For the original adaptive design on the same calendar, budget 48 boards and 144 records. Only day 9 permits skipping four reads per remaining 12-board block. Also show a hypothetical retrospective bill for only the stopping size. Score the same original adaptive estimator for both comparisons.
- Alongside defaults compare existing ownership, advance purchase of at least 48 boards, equipment at KRW 10,000 per hour and mandatory retention of 101 XMC boots. With no TalTech prices or timing, compare only read counts through round 10 versus each board's last assigned round. The five panels share chips, so do not sum savings.
