# Signed residual policy and comparison groups

[Korean edition](../../ko/validation/SHRINK48_POLICY.md) · [Original](../../../validation/SHRINK48_POLICY.md) · [Report](../shrink48.md)

Plan 37a62e8. The structural prior and penalty strengths are exploratory choices informed by previous replays, pilot moments and pilot exclusion checks. The refit measures sensitivity of the three slopes conditional on these choices. Earlier base estimates and interval tables also remain exposed to the development compositions. No new external assignment has been scored.

Use the fixed anchor in src/shrink48_external.py. At 0.2 pp and 36 chips start at taper and use the middle fraction, level and signed method differences. At 48 and at 0.5 pp with 36 use margin, level, middle and upper fractions. Use small signed shifts elsewhere. Form bands from all reserved scores plus reached continuation triples only. Compare the anchor alone as an ablation.

For each target and stop use X = (taper minus joint, taper minus stable, margin minus taper). Minimize mean squared error about the anchor plus three times mean squared movement, half the diagonal quadratic from the movement Gram matrix, and 100 times the mean squared within-window average movement. Pool the two original pilot batches with equal frame weight. Round the three slopes to ten decimals. Clip the final point to [0, 100] and keep the margin shift and half width.

Keep one table for deployment and eight refits for evaluation. Remove both windows from both batches and refit the previous selector too. Evaluate all on matched draws. Check mean errors, condition counts, paired changes and the root mean squared change in predictions under refitting. Use four primary pair comparisons per external cell and five secondary comparisons per refit cell, with separate simultaneous normal approximations. Keep the anchor and remaining 33 prior 0.2 pp / 36 cells visible alongside the nine. No adaptation after scoring.
