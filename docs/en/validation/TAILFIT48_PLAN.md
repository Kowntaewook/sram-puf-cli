[Korean edition](../../ko/validation/TAILFIT48_PLAN.md) · [Original](../../../validation/TAILFIT48_PLAN.md) · [Report](../tailfit48.md)

# Conditional upper residuals and lower margins at 48 boards

Freeze against b71cdee before scoring stream 10. Stream 9 is development and replay. Replay the old 54,175 upper losses where recall48 covered and recover48 ended below the reference. Compute separate selection and short-reading errors after prediction at fixed IDs and weights. Count all misses, transitions on each side, earlier lower-cut recoveries, and the fixed stream 6 cohorts separately.

## Locked rule

- Preserve recover48 schedules, estimates, 48-board cap, alerts, standard errors, unsupported cases and every interval below 48 paid boards. Apply the new rule only at 48 with an active recover48 model. Do not use window or frame labels, full ranks, unobserved pairs or reference means for inference.
- On legacy51 and mix57 use the first 1,000 draws of block zero at paid 48 for each target in the 24 original windows and the 25 even-indexed additional windows per frame. Indices start at zero. Fit a 0.98 quantile of (reference minus estimate) / pooled SE minus the frozen signed prediction r. Use the original features, r and the sparse risk score. Use 55 histogram boosting trees with up to 12 leaves each. Fit 392,000 draws and freeze the portable model. Development explored alternatives on up to 5,000 assignments per paid cell from all 74 windows in both frames. The remaining 25 windows per frame are outside fitting but informed development.
- Keep the old lower floor. Replace 1.10 in the lower margin by 0.75 for standardized full-prefix peak below 0.20, otherwise 0.50. Keep the exact protected upper limit when the risk score is at least 0.02. Else replace 1.50 by min(3.40, 1.32 q + clip(q − 0.80, 0, 0.60)), where q is the fitted quantile. Retain the old 0.25 minimum on each side and percentage clipping. The displayed alert still uses 0.50. These are development choices, with no distribution-free guarantee.
- Pair recover48 with tailfit48. Include recall48, changing each side alone and replacing the unprotected upper coefficient by 1.00 with the new lower side in mixed frames. Compare each method on identical draws.

## Evaluation

Stream 10 uses seed 205007001 plus the old source and window offsets. Verify disjoint seeds. Use 20,000 ordinary assignments per large-frame natural and cost row, 40,000 per reachable conditional event, reusing identical events. Sample the union for paid 36 at target 0.2 separately. Never add the stopping and paid views. Count alarms and transitions once using paid events. Report mean widths and coverage excess over 95 with equal cell weights at 48 and across mixed paid cells. Check identical bills, RMSE, point errors and alarm decisions. Require lower mean width and excess at 48 and across mixed paid conditions with unchanged recall and precision.

Require at least 95% empirical coverage in every reachable stop and paid cell and in every nonempty mixed sparse subset of those cells, including unflagged draws. Sparse means at most one measured unit among the top ceil(0.05 N) by full score, stable frame order. Show empty rates as undefined. Report adjusted one-sided Wilson lower bounds with the original Bonferroni families per source and method across planned conditional views, separately for natural and sparse checks. Report original, additional, and additional windows outside fitting. Keep failures and new losses visible. No changes based on stream 10. This tests new assignments of overlapping device data.
