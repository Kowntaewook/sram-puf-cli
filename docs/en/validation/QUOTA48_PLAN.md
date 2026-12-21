[Korean edition](../../ko/validation/QUOTA48_PLAN.md) · [Original](../../../validation/QUOTA48_PLAN.md) · [Report](../quota48.md)

# Current measurements with a fixed inventory

Freeze from 1eebaba before scoring the new two-stage design. Identify the 86 old raw stop cells with absolute bias increases and nine extra cells with joint increases against native48. Reconstruct the signed bias contributions, changes in variance and squared bias. Compare the same keys on new draws and retain the complementary cells. Keep the 20 raw windows, two earlier combinations and two extra combinations separate.

## Design and scope

No historical records, board-level reference scores, fitted mean, record label or target population scores may enter the new live point or interval calculation. Use the nominal 345-board inventory of AuthentiMem RTNV in registered part order. Group its 23 parts into 15 strata by pooling IDT and pooling REA. Keep AMI, CY and ISSI parts separate. We inspected this panel and its summaries during development. The design is specific to this inventory.

Compare the original random schedule under lean48 with a current-only mean using every paid board's available pair mean and a normal 1.96 finite-population interval. These earlier-schedule comparisons may run before freeze. For each window i use 55007001 + i for 20,000 ordinary draws and base seeds 56007001 and 57007001 in native48_draw for separate conditional 24 and 36 stops, each 3,000.

In the replacement design measure three uniform distinct pilot boards with nine records each. Use their sample standard deviation divided by the square root of 24 or 36 to select the first nominal size meeting the target, else 48. This is a pilot decision, not the previous sequential test. Pay for the maximum of the decision and original reservation. Count pilot boards exactly once. Select remaining boards uniformly without replacement within each residual stratum. Each short board gets an independently uniform triple. Extrapolate only residual stratum means. The resulting point is conditionally unbiased for the finite-panel mean under this design.

The even control cycles across strata. Its half-width is 4.5 divided by the square root of paid boards minus three (the subtraction is inside the root). It uses no fitted table. The quota48 design uses a frozen allocation and radius table developed from dispersion in 02–10, 11–19, 01–09 and 12–20. Minimize projected variance with integer full and short counts. Use the maximum projected standard deviation across these four windows times 2.25 rounded up to the next 0.01 pp. This is empirical calibration. No mean scores are stored. Keep both routes separate. Neither case establishes validity for new inventories.

## Replay

For window index i and target index j in ascending order, use seeds 58007001 + 100i + j for 20,000 ordinary pilot assignments. Use independent seeds 59007001 + 100i + j for 6,000 conditional pilot assignments per early stop by rejection. Use ordinary 48 decisions. Never pool early conditional draws into natural frequencies or cost. Couple the two new designs by the same pilots and within-stratum draws. The old and new designs have different observation laws. Compare their cell summaries without treating their draws as paired. Require 3,000 or more observations and report observed coverage against 95% in every primary stop. Report Bonferroni-adjusted one-sided Wilson lower bounds by method and phase, separately for stops and natural. Report overcoverage as the average positive part above 95%, along with deficits. Verify budgets, isolation, input checks, analytic accuracy and unweighted cell summaries. Do not retune on these results.
