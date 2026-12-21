[Korean edition](../../ko/validation/DUET48_PLAN.md) · [Original](../../../validation/DUET48_PLAN.md) · [Report](../duet48.md)

# Independent alert and margin decisions at 48

Freeze against 5809d53 before running the full grid. All previous streams count as development. We used the first 5,000 draws of each stream 5 mixed paid 48 cell to examine measurement variability, group separation, order statistics and shrinkage. We also checked the 19 earlier stop-48 cells with a gate48 lower bound below 95.6%. We never use source, window identity, first-record inclusion, ranks of unseen devices or reference errors for prediction. This is empirical calibration on overlapping measurements.

## Intervention

- Keep gate48 on every ineligible sample and below 48 paid boards. Freeze the schedule, point estimate, groups, reservations and cap. At 48 start with the no-alert visible margins. A signal can only extend the upper endpoint.
- From all measured scores compute the share of squared deviations explained by group means. From the fully observed boards compute the peak mean record offset divided by the nonpilot sample SD, and the fraction agreeing in sign at that peak. For the original signal require share at least 0.55 and peak at least 0.20 before granting the original upper extension.
- Choose cuts without reading the alert. For standardized median at least 0.10 cut the lower margin by 20% if peak is at least 0.25. Cut the upper margin by 25% if peak is below 0.15 and agreement is below 75%. Otherwise leave this region alone. Below median 0.10 cut the upper margin by five times (0.075 minus median), clipped to [0, 0.25].
- Compare gate48, alert_only, trim_only and duet48 on identical samples. Report the joint effect directly. Include upper48 and gate_only as historical anchors. At 48 gate_only is the original no-alert interval.

## Evaluation

Rebuild streams 0–6 with their original Wilson families. The 160 wider cells are selected from stream 6 by comparing gate48 to upper48. Carry their identities to the other streams. Reproduce the 7,871 losses against gate_only on stream 5 and follow individual assignments by side, including how many of the earlier 6,984 restored cases remain covered. Report all new losses. Count detector events once using the mixed paid view.

Use stream 7 at base seed 140007001 plus existing frame and window offsets. Verify disjoint seeds. Reuse the stream 6 design with 20,000 ordinary assignments per cost and natural row and 40,000 per reachable conditional cell. Reuse identical event draws and sample the paid 36 union at target 0.2 separately. Keep the one-sided Bonferroni Wilson adjustment per frame and method over both conditional views including unreachable planned rows, and the separate natural family.

Require at least 95% observed coverage per reachable stop and paid cell. Report all adjusted lower failures. Check exact cost and point-error parity. Compare equally weighted mixed paid width and excess over 95% against gate48 overall, at 48 and in the historical cohort. Report regressions and uncertainty from assignment separately. The same devices are reused. No tuning based on stream 7.

## Numerical amendment before results

The first run was stopped before producing any result tables. A synthetic schedule with a mathematical peak of 0.25 gave 0.2499999999999969 in the array path and 0.25 in the live calculator. Treat values within 1e-12 below inclusive thresholds as equal in the new decisions, and use the complementary strict comparison at 0.15. The empirical parameters and seeds remain frozen. Restart every assignment from scratch.
