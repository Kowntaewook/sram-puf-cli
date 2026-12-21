[Korean edition](../../ko/validation/RADIUS48_PLAN.md) · [Original](../../../validation/RADIUS48_PLAN.md) · [Report](../radius48.md)

# Matched evaluation of shorter finite-frame intervals

Freeze the radius rule and comparisons against ff7ca77 before scoring additional assignments and windows. Earlier flex48 tables on all frames were available. Exploratory work used nine existing legacy51 windows (indices 20, 0, 2, 1, 4, 19, 21, 22 and 23), stream 0 conditional simulations with 6,000 assignments per decision. We inspected uniform cuts, changes to the short-reading term, dispersion ratios and sampling fractions. These data are development evidence. Fresh randomization and record combinations still reuse hardware.

## Fixed rule and outcomes

Retain the flex48 schedule, group weights, stopping, reservations, point estimates and variance estimate. With at least 48 units let f=(b−3)/(N−3) for b paid units. Let B and P be the current stratified and pooled residual variance terms before adding the within-unit term. Set g=clip(3−4B/P,0,1), or 1 when P is zero. With z0=1.96+0.5(1−f)², replace the former multiplier z by z0+sqrt(f)g(z−z0). For small frames reduce 3.0 to 2.35. Keep clipping to [0,100] and zero variance as a miss. The constants are empirical. No retuning on the checks below.

Primary goal for each stream and frame is observed coverage at least 95% in every reachable stopping and paid cell, without increasing mean width or mean positive excess above 95%. Assess natural stopping separately. Report one-sided Bonferroni Wilson lower limits with the previous family definition per method, frame, phase, view and stream. Include all planned cells in each correction. Count unreachable events explicitly. Track bias, RMSE and record costs for equality. Small frames have no early decisions. Do not claim distribution-free coverage. Report all misses in either kind of check.

## Comparisons

- Reproduce flex48 on both published streams (0 and 1). Preserve 20,000 ordinary assignments and conditional counts, matched pilot enumeration, the paid 36 mixture at 0.2 pp, target grid, 48-device cap and 20/2/2 phases. Check the prior results for all frames and conditions. Include an intermediate control with g=1 and another with no supplementary multiplier (z0). Report the original narrow, normal, no_pool and flex48 path in that order so the width increments add exactly, subject to rounding. This decomposition is order dependent.
- Use two additional streams (2 and 3) by adding 20 million to the respective prior seeds. Use all six earlier frames, including the two small sources, without fitting. Always compute record cost from ordinary assignments alone. Compare against the same reservations at fixed 48, or 315 records averaged equally over targets. The nonoverlapping pilot/conditional draws serve evaluation only.
- For legacy51, mix57, SCuM and L-PoPI, enumerate every further nine-of-twenty combination with all 36 pairs already present in the original 24 windows. Require 50 additional windows in lexicographic order. Verify that reused pairs agree. Use streams 2 and 3 with a further 20 million offset and window indices 0 to 49. Treat the 50 as one family per frame, method, stream and view. These are checks of different combinations, not independent new devices.
- Report unweighted averages of evaluable cells. Use the same hit, miss and cost conventions for all methods. Do not replace the previous command or overwrite earlier results.
