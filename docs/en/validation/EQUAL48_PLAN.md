[Korean edition](../../ko/validation/EQUAL48_PLAN.md) · [Original](../../../validation/EQUAL48_PLAN.md) · [Report](../equal48.md)

# Balancing misses at 48 boards under two explicit constraints

Commit e211af0 is the reference for issue #3. Freeze the code, offsets, comparison groups and verification rules before stream 16. Use all 74 overlapping windows per frame in development. Stream 16 is a reassignment of the same devices. Never retune using its scores.

## Tradeoff and decision criteria

On the same fixed sample the coverage percentage equals 100 minus both miss percentages. At coverage above 95%, reducing both counts cannot also reduce excess coverage. Report both policies even if either misses a target. Compare on the mixed 48-board paid events (two frames, four targets, 592 cells, 40,000 draws per cell).

- The default equal48 policy targets no more lower and no more upper misses than lower48. Check the maximum absolute cell gap between miss rates and the equal-cell mean width against lower48. Report the change in excess coverage.
- The optional compact policy targets fewer misses on each side than limit48 and fewer lower misses than risk48. Check whether the maximum gap, mean excess above 95% and mean width fall versus lower48. Show both counts against all references and quantify any lost gains.
- Keep schedules, bills, estimates, RMSE, protection, alerts and the 48-board cap fixed in both policies. Require observed coverage of at least 95% in each supported decision and paid cell and every nonempty sparse subset. Report one-sided Wilson bounds with the existing Bonferroni families by frame and method for conditional, sparse and natural outcomes separately. No guarantee for unseen devices.
- Count sparse draws including those without an alert. The label means at most one of the top ceiling of 5% by complete score, breaking ties in original order. Compute labels only for training and scoring. Give sparse widths and coverage draw weights and gap means equal weights per nonempty cell. Report the sparse maximum, sparse and overall regressions and paired simulation uncertainty on mean rate changes.

## Diagnosis and calibration

Replay stream 15. Trace legacy51 new_47 at 0.2 pp and new_50 at 0.5 pp and separate complete-measurement selection error and short-reading error at fixed weights for each side. Identify all 101 sparse cells whose gap grew relative to risk48. Lock membership by frame, window and target, split into 49 lower-dominant and 52 upper-dominant, and track the other 195. Check which historical changes recur on stream 16. Attribute the effects of changing each side with one-endpoint controls.

Apply corrections only on the previously active 48-board path. Use current measurement summaries and the two lower48 margins. Keep the original lower floor factor 0.57 and the minima of 0.08 and 0.06 standard errors. Train four bounded regressions on the first block of 5,000 paid draws per cell of stream 15, with a separate term for all 517,746 sparse draws. Calibrate intercepts on the second block and all sparse draws. The sparse observations overlap both blocks. These are development sets. Use the same fitted coefficients for both policies.

Stream 16 uses seed 347007001 and pre-existing offsets. Draw 20,000 ordinary schedules per natural condition and 40,000 per reachable conditional event. Reuse identical events and count losses only once in the paid view. Use identical draws for every comparison.
