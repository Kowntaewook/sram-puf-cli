[Korean edition](../../ko/validation/RECOVER48_PLAN.md) · [Original](../../../validation/RECOVER48_PLAN.md) · [Report](../recover48.md)

# Recovering lower misses and covering sparse draws

Lock against f290afd before scoring stream 9. Previous results, including stream 8, are development evidence. Retain the measurement protocol, reservations, points and 48-board cap. No frame identifiers, ranks, window names, unobserved readings or reference means enter the live calculator.

## Model and controls

- Learn separate signed standardized residual and sparse-selection scores at each paid count. Use the first 1,000 assignments of block zero of every stream 8 paid event in the 24 original windows of legacy51 and mix57. These labels are available only during offline training. We examined up to the first 5,000 draws per paid cell, including the 50 additional windows, when choosing features and constants. Report those additional windows separately. They are outside model fitting but were used in development.
- Fit 60 and 65 histogram gradient boosting trees, respectively, with at most 12 leaves per tree. Freeze the portable models with the calculator. Use the previous interval and alert for unsupported cases, including a ratio of measured SD to mean outside the highest-variance group outside [0.18, 1.05]. Keep point and limits within the percentage scale.
- Let r be the fitted signed residual in original pooled standard errors and p the classifier score. In those units set left = max(0.25, a − r) and right = max(0.25, b + r + c I[p ≥ 0.02]). Use (a, b, c) of (0.62, 0.85, 0.25), (0.60, 0.85, 0.35), (0.77, 1.28, 0.87), (1.10, 1.50, 1.90) at 24, 30, 36, 48 paid boards. At 48, if the old lower cut was 32% and r ≤ 0, retain at least the duet48 lower margin. Issue an alert at p ≥ 0.50.
- Compare recall48 and recover48. In mixed frames retain duet48, remove the buffer, enable it only on alerts, or remove the lower floor. Reconstruct the stream 8 lower losses relative to duet48 and sparse coverage relative to recall48. Decompose the reference minus the paid estimate using the fully read score on the same selected boards and weights, after prediction.

## Checks

Run streams 8 and 9 on the same frames. Use seed 182007001 for stream 9 plus the previous source and window offsets. Check disjoint seeds. Draw 20,000 ordinary assignments per cost and natural row and 40,000 per reachable conditional event. Share identical events and sample the paid 36 union separately for target 0.2. Keep the one-sided Bonferroni Wilson lower bounds by source and method across both planned conditional views, separate from natural results.

Require at least 95% empirical coverage per reachable stopping and paid cell. For the mixed frames score sparse draws at every eligible count in both views, including unflagged draws. The label is at most one observed device among the top ceil(0.05 N) by full score, with stable frame order. Require at least 95% observed coverage in each nonempty sparse cell and report pooled coverage, the minimum, and adjusted lower failures using the same planned families. Empty subsets have no rate. Use only paid draws for detector summaries and historical loss counts. Preserve recall and improve precision at 48, compare other counts, and report new losses and gains. Compare equal-cell mean widths at 48 and across mixed paid cells. Check all point errors and bills for exact parity with recall48. No retuning on stream 9. This assesses repeated randomization of overlapping data and cannot establish transfer to new devices.

## Implementation audit before reading the results

The 48,000 training examples at paid 30 use the stream 8 generator with key 30. Evaluation shares the identical event with decision 24 and uses key 24. These examples come from the same frame and a separate randomization. The other 480,000 training assignments match the beginning of their paid evaluation blocks. The committed model and training inputs remain fixed.

The scalar output now exposes the raw interval scale separately. The calculator and vector implementation fall back to recall48 for a zero mean outside the highest-variance group. This unsupported input cannot occur in the experiment. Each of the 149 mixed frame and window combinations contains at least three groups where every pair is strictly positive. All groups contribute measured scores. We checked this invariant before recording results and retained the running batch. The original freeze at b74f30e remains in version history. The revised manifest covers the distribution code and these clarifications.
