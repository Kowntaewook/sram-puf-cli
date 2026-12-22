[Korean edition](../../ko/validation/LIMIT48_PLAN.md) · [Original](../../../validation/LIMIT48_PLAN.md) · [Report](../limit48.md)

# Lower misses and the worst conditional gap at 48 boards

Freeze limit48 and the following comparisons against 6c6f181 before scoring stream 13. This tests reassignment of the same measured boards. The overlapping record windows, including new_50, have been used in development.

## Historical diagnosis

Reproduce within48 in stream 12 and match its rows, bills, alerts and paired events. Count the paid 48-board view once. A lower miss means the reference is below the reported lower endpoint. Split the net increase since sides48 into losses and recoveries. Decompose the historical count in order by replacing the unprotected lower equation, replacing the protected one, changing the original floor multiplier from 0.75 to 0.57 and then removing the floor. Hold the other endpoint fixed for floor controls. Separate board selection and short reading errors at unchanged sampling weights. Track the four legacy51 new_50 targets including 0.5 and the new maximum across all 592 cells.

## Rule

- Keep the within48 shift, risk, residual quantiles and observed features. Calibrate on the first 5,000 conditional draws of each of 592 stream 12 cells, using all 74 windows per frame. Compare the mean and large cell gaps, excess misses and width in a smooth penalized objective. Estimate its width term with the first 256 draws per cell. Penalize absolute gaps above 0.95 percentage points, targeting a combined miss rate of 1.15% and an average signed lower minus upper difference of −0.06 percentage points. These are calibration targets, not acceptance criteria.
- Clip the two linear scores to [−0.16, 0.25]. After fitting add 0.005 to the unprotected lower score. Change the fixed protected offsets from +0.007 and −0.045 used during fitting to +0.017 and −0.030 standard errors. These choices used development draws only. Set minimum margins to 0.15 and 0.10 standard errors and restore 0.57 of the original eligible lower floor. Keep the previous rule outside active 48-board cases. Use no frame identifiers, record labels, ranks or unmeasured scores in prediction.
- Compare within48 and limit48 on identical draws. Include sides48, lower-only and upper-only changes, restoring only the sides48 floor to within48 and changing only the unprotected lower equation without the floor.

## Evaluation

Use seed 275007001 plus the previous offsets, checking separation. Generate 20,000 ordinary assignments per large-frame natural/cost cell and 40,000 per reachable conditional event. Share identical events between decision and paid views and separately draw the paid 36 union at target 0.2. Label sparse draws after prediction by at most one of the top ceil(0.05 N) complete scores, including quiet assignments and using stable ties.

Require at most 48 paid boards, identical bills, point estimates, RMSE and alert behavior including protection at 0.02 and alerts at 0.50. Require at least 95% observed coverage in every supported decision and paid cell and every nonempty mixed sparse subset. Also report minimum one-sided Wilson bounds with the previous Bonferroni families per frame and method, separately for conditional, sparse and natural analyses. Leave empty rates undefined.

Compare total lower misses, maximum absolute difference between the two miss rates across all 592 paid 48-board cells, mean width and mean coverage above 95% on stream 13. Report both tails, pooled and equal-cell gaps, gains and losses, width increases, and the 296 nonempty sparse cells with draw-weighted width and coverage. Retain the previous stream 11 sparse subsets and show other stop sizes. Keep all coefficients fixed after scoring stream 13.
