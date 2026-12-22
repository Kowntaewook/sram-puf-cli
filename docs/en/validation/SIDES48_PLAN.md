[Korean edition](../../ko/validation/SIDES48_PLAN.md) · [Original](../../../validation/SIDES48_PLAN.md) · [Report](../sides48.md)

# Balancing two-sided misses at 48 boards

Freeze the policy against 7eccfb7 before scoring stream 11. Diagnose the stream 10 draws where recover48 covered the reference and the tailfit48 lower endpoint exceeded it. Replace short readings with complete scores on the same devices at identical weights after prediction. Decompose point minus reference into selection and reading components. Measure the role of prior upper protection by removing it on the same draws and separating unprotected, protected quiet and alerted sparse assignments.

## Policy

Keep the schedule, maximum of 48 boards, point, 0.02 protection trigger and 0.50 alert of tailfit48. Keep its exact interval below 48 or outside model support. At 48 use only observed quantities and frozen predictions. Whole-frame ranks, outcomes and window or frame names are excluded from live prediction.

Calibrate bounded linear changes to both margins using 1,000 draws per target and window at paid 48 from the first block of stream 10. Use the original 24 and the 25 additional windows with odd suffixes per frame in legacy51 and mix57. Penalize smooth differences in the two miss rates per cell, departures from a development miss target of 0.014, width, cell width increases and large weights. Round the coefficients to hundredths and drop the lower reservation coefficient and the positive residual hinge. We inspected up to 5,000 draws per paid 48 cell in all 74 windows per frame, including the remaining 25, to choose these settings. The 0.014 is a calibration parameter for this surrogate. The evaluation target stays 95%.

Apply the frozen coefficients and scaling in src/sides48.py. Clip the lower change to [−0.12, 0.25] and upper to [−0.35, 0.28]. Split any combined increase above 0.10 equally between the changes. Cap the unprotected upper coefficient at 2.70. Protected rows use lower coefficient 0.25 and upper coefficient 3.25 when the standardized position peak is below 0.20, otherwise min(3.40, 1.20 + 1.30 q) with q the frozen upper residual quantile. Add the original signed shift on the upper side and subtract it on the lower. Keep a minimum of 0.25 standard errors on each side and 75% of the inherited lower floor. Clip endpoints to [0, 100].

## Tests

- Compare tailfit48 and sides48 on streams 10 and 11. Include recover48, changing either side alone, removing the historical upper buffer and keeping the former protected upper endpoint with all other new changes. Use 228007001 for stream 11 with previous frame and window offsets. Check disjoint seeds. Use 20,000 ordinary draws per large frame cost and natural cell and 40,000 per reachable conditional event. Reuse identical events. Draw the paid 36 union separately at target 0.2.
- Require at least 95% empirical coverage per reachable decision and paid cell and every nonempty mixed sparse subset of those cells. Sparse means at most one measured unit among the top ceil(0.05 N) by complete score with stable ties. Include unflagged assignments. Report one-sided Wilson lower bounds using the previous Bonferroni family size by frame and method across both planned views. Check sparse and natural families separately. Leave empty rates undefined.
- Assess imbalance by the absolute difference between lower and upper miss rates at paid 48, pooled across draws, then averaged in absolute value across cells. Report both for all and sparse draws. Compare equal-cell mean widths and coverage excess at 48 and across all mixed paid cells, plus pooled sparse coverage and width at 48. Require lower pooled imbalance, mean width and overcoverage at 48. Track gains, new losses and any wider cells. Use paid events once for these counts. Verify unchanged point errors, billing, alarms, precision and recall. Split original, additional fitted and additional excluded windows.
- Keep the policy unchanged after stream 11. This tests reassignment within overlapping records and devices. New hardware generalization remains untested.

## Reporting clarification before reviewing stream 11

The initial freeze is b4af903. While the batch ran, independent review found that the live CLI still displayed the original lower floor even though the calculation already used 75%. The output now labels the original value separately and reports the applied floor. No interval, sampling, prediction or scoring code changed. The manifest includes this display correction and the development refit script.
