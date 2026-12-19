# Stops and 55 historical losses

[Plans](README.md) · [Korean](../../ko/validation/MARGIN48_PLAN.md) · [Original plan](../../../validation/MARGIN48_PLAN.md)

Freeze the groups before evaluation using b657618 and the pooled exact-stop rows. A loss requires both absolute bias and RMSE to increase. The 47 losses to joint and the eight remaining losses to partial within loss11 do not overlap. Preserve comparison with the 31 previous cells and report all other regressions. Re-evaluate each reference and candidate on the same new allocations.

For XMC compare joint (the scaled point), taper and margin. Keep every point unchanged. Based on the previous minimum of 96.30%, shorten both taper half-widths by 2.5% at output only. Use the ordinary and rare streams in margin48_study.py. Report all 2,664 pooled exact stops, 288 matched cost comparisons and the fixed46 controls. Do not count conditional draws as cost trials.

For AuthentiMem retain all 17 previously seen compositions. Use the eight known ones to fit any new parameters and determine widths on separate draws. The inspected errors on the other nine inform the analysis. Report them as replays. Add two new removals from the low, middle and upper bands used by taper48. Remove 3/14/3 or 9/2/9 chips using default_rng with seeds 20509101 and 20509102 and the first window to select the same chips for both windows. Do not use composition labels or the population mean to choose corrections during prediction. Include an ablation reversing the four highest-count loss cells. Freeze the external corrections and widths before scoring.

Primary requirements are no extra readings or expense relative to taper, no more than 48 distinct chips, at least 95% observed coverage in each pooled stop cell including rare stops, smaller mean width and less excess coverage. Compare mean cell absolute bias and RMSE on the fixed subsets, all 408 old cells and 48 new cells. Separately report ordinary draws and simultaneous lower bounds. These are reassignments of recorded chips.
