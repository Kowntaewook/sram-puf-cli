[Korean edition](../../ko/validation/WITHIN48_PLAN.md) · [Original](../../../validation/WITHIN48_PLAN.md) · [Report](../within48.md)

# Conditional control of lower and upper misses at 48 boards

Freeze the interval calculation and evaluation design against 3df86d9 before scoring stream 12. Compare within48 with sides48 on matched draws. Keep tailfit48, one-endpoint changes and uncalibrated residual quantiles as controls. The earlier record sets overlap. This tests new assignments of existing boards.

## Diagnosis and development

Replay stream 11. Use only paid 48-board events for paired counts. Record losses where tailfit48 covered and sides48 missed above, subtract recovered upper misses, and separate changes to the unprotected upper coefficient, joint limit, upper limit and protected endpoint in this order. On the losses, decompose reference minus estimate into the effect of selecting boards and using short readings at fixed weights. Use full scores only in evaluation and training labels.

Define sparse assignments after prediction by observing at most one of the top ceil(0.05 N) complete scores, using stable ties. Include quiet draws. Fix the 225 sparse cells with an increased absolute gap between tail miss rates in stream 11 using frame, window and target. Keep the other 71 and the 111 lower-dominant and 114 upper-dominant subsets separate. Compare the three complete rules on fresh draws within those same subsets. Count cases where a difference of one or two draws explains the original increase.

Fit two conditional 0.98 quantiles of opposite signed standardized residuals. Inputs include the previous observed summaries, predicted shift, risk and upper quantile, plus measured variability and the estimated position effect of the short triples using complete readings in the same group. The calibration penalizes within-cell tail gaps and excess misses in all and sparse assignments. Learn separate changes above and below the prior protection threshold. Use the original 24 and the 25 odd-suffix additional windows per frame, 1,200 rows per cell for the quantile trees and 5,000 per cell for calibration. Add sparse examples from the next 20,000 assignments per fitted mix57 cell to the sparse objective. Development used partial draws from all windows including those excluded from fitting. The files in validation/within48.sha256 fix the coefficients and final adjustments.

## Evaluation

- Retain the original point, schedule, 48-board maximum, 0.02 protection and 0.50 alarm thresholds. Retain the exact previous interval below 48 paid boards and outside support. Use no frame or window identifiers, historical cell labels, hidden ranks or unmeasured scores for prediction.
- For stream 12 use seed 251007001 with existing offsets. Check seed separation. Draw 20,000 ordinary assignments per large-frame natural and cost cell and 40,000 for each reachable conditional event. Reuse identical events in both views and draw the paid 36 union at target 0.2 separately.
- Require at least 95% empirical coverage in every reachable decision and paid cell and every nonempty mixed sparse subset. Report minimum one-sided Wilson lower bounds with the prior Bonferroni family size by frame and method for both views. Assess sparse and natural coverage separately and leave empty rates undefined. Verify identical measurement bills, RMSE, alarm decisions, precision and recall.
- Primary balance metric is the equal-cell mean absolute gap at 48, separately on all 592 cells, 296 nonempty sparse cells and the fixed 225. Also report maximum and pooled gaps, counts improved and worsened, and both miss totals. Compare mean width and coverage above 95% at 48 and across mixed paid events, plus sparse draw-weighted width and coverage at 48. Report any increases and paired losses as well as gains. Keep the policy fixed after seeing stream 12.
