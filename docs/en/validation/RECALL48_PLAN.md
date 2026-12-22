[Korean edition](../../ko/validation/RECALL48_PLAN.md) · [Original](../../../validation/RECALL48_PLAN.md) · [Report](../recall48.md)

# A measured group tail and asymmetric margins at 48

Freeze against 4597fad before scoring stream 8. Development used stream 7, including the first 5,000 assignments of each mixed paid 48 cell for exploratory comparisons of observed order statistics, group variation and margin cuts. All prior windows and devices count as development data. This is a new randomization on those frames.

## Decisions

Keep duet48 on ineligible samples and below 48 paid boards. Keep its schedule, reservations, cost and point estimator. At 48 identify the unique group with the largest observed sample variance. Require at least two unmeasured members there. Keep a previous alert within this gate and admit a second path if the group's second largest score is below 0.40 or its mean is below −0.95 in units standardized by the mean and sample SD of all 48 observed scores. Use the measured score even for a short reading. This is a heuristic. The detector has no access to sources, scenario labels, full ranks, hidden observations or errors.

Start with the same visible no-alert margins. The signal adds 5% of the visible upper margin, capped at 100. Remove the old 25% high-median cut. Keep the linear upper cut of 5 times (0.075 minus standardized median) clipped to [0, 0.35]. Retain the old lower cut, increasing it to 32% for standardized median at least 0.10 and between-to-pool variance ratio below 0.70. Use duet48's threshold tolerance of 1e-12. Compare the original duet48, the new alert with old cuts, the old alert with new cuts, and both changes. Include gate48 to define historical losses.

## Checks

- Replay stream 7 and match archived duet48 rows and bills. Reconstruct lost cases relative to gate48, including direction, upper branch, sparse overlap and recovery. Partition sparse rejections by the original signal, share and record peak, in that order. Count newly missed cases relative to duet48 separately. Track the 160 wider cells defined in stream 6 and the other 432. Check every reachable mixed paid 48 cell in older streams 0–6 against its archived comparator, with original sample sizes and Wilson families. At 48 both conditional views coincide.
- Draw stream 8 using seed 160007001 plus the existing source and window offsets. Check seed separation. Use 20,000 ordinary draws for costs and natural results per target and 40,000 per reachable conditional event. Share samples for identical events. Draw the paid 36 union separately at target 0.2. Keep the original one-sided Bonferroni Wilson families per source and method across both planned conditional views, with natural results separate.
- Require observed coverage of at least 95% in every reachable stop and paid cell. Report all adjusted lower failures. Check the 48 cap, costs, point errors and earlier stops for exact parity. Compare equal-cell mean excess over 95% and width on mixed paid cells overall and at 48. Count increases too. Use measured top-count labels only after prediction, counting the mixed paid view once. Require higher 48 recall and report precision, false-positive rate, missed events and interval losses separately. No retuning on stream 8.

## Numerical and reporting amendment

We stopped the initial batch before any results were written. A synthetic median exactly at 0.10 rounded to opposite sides in scalar and vector calculations. Apply the same 1e-12 convention to the inherited upper radius for the new methods and leave the historical comparators untouched. Also report both historical conditional views, since identical hits used different Wilson family sizes in streams 0–3. All draws restart with the original seeds and empirical parameters.
