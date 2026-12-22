[Korean edition](../../ko/validation/RISK48_PLAN.md) · [Original](../../../validation/RISK48_PLAN.md) · [Report](../risk48.md)

# Risk-dependent adjustment of both margins at 48 boards

Freeze risk48 against 83d7181 before drawing stream 14. The comparison uses the same devices and overlapping record windows as development. Reassignment is the only new source of variation.

## Diagnosis and calibration

Replay stream 13. Check the original limit48 cells, bills, protection and alert counts. Reconcile the 27,014 additional upper misses relative to within48. Replace the 0.25 standard error upper minimum with 0.10, then substitute the unprotected and protected upper equations, in order. Split new upper losses into selection and short-reading errors at fixed weights. Track all 296 nonempty sparse cells and separately track mix57 new_43 at 0.4 pp.

Use all 74 windows per frame for development. Fit on the first 5,000 paid 48-board draws per cell of stream 13 and also use all 517,828 sparse assignments from that stream for the sparse term. The first block contributes to both terms where applicable. Inspect earlier stream 12 sparse draws during development. Neither is a holdout. Hidden scores and sparse labels are used only to construct training and evaluation targets and subsets. Use the observed risk score, within48 and limit48 features and measured noise to adjust the lower and upper margins separately. Preserve the original 0.57 floor multiplier. Apply signed adjustments clipped to [−0.27, 0.36] with development offsets +0.011, −0.030, −0.006 and −0.072 in lower unprotected, lower protected, upper unprotected and upper protected order. The new minima are 0.08 and 0.06 standard errors. The same adjustment architecture using only risk terms for the four projections is a separately fitted control. Include within48, each endpoint alone and the historical upper minimum change alone.

## Fixed evaluation

Use seed 299007001 plus existing source and window offsets. Check separation from earlier seeds. Draw 20,000 ordinary assignments for each natural or cost condition, 40,000 per reachable decision and paid event. Share identical events and separately draw the paid 36 union at target 0.2 pp. Include quiet draws. The sparse label uses at most one of the top ceiling of 5% of complete scores with stable ties. Empty cells have no rate. Use the paid view alone for loss counts.

- Compare risk48 with limit48 on identical draws. Retain all schedules and point estimates, the 48-board cap, bills, RMSE, protection at 0.02 and alarms at 0.50. Apply changes only on the prior active 48-board path.
- Require at least 95% observed coverage for every supported stop and paid cell and every nonempty mixed sparse subset. Report minimum one-sided Wilson bounds with the same Bonferroni families by frame and method for conditional, sparse and natural outcomes separately.
- At 48 paid boards compare total upper misses across 592 cells, maximum absolute difference between lower and upper miss rates across 296 nonempty sparse cells, equal-cell mean excess coverage above 95% and mean width. Report sparse draw-weighted width and excess, sparse upper misses, both means and maxima of the gaps, the prior and new worst sparse cells, lower regressions, affected counts and the score-only comparison. Report paired Monte Carlo uncertainty for mean changes. Keep the model fixed after stream 14.
