[Korean edition](../../ko/validation/LEAN48_PLAN.md) · [Original](../../../validation/LEAN48_PLAN.md) · [Report](../lean48.md)

# Repeated measurements with a smaller reference archive

Start at 7b232ad. Fix the 46 original losses from native48 versus band48 using the primary raw stop cells. Decompose signed bias into the historical level gap, the unweighted update including clipping and the remaining weight effect. Test those keys and the other 194 separately on new draws. Count losses even when Monte Carlo precision is limited.

## Development and reference

Retain all 345 RTNV devices, all original scores and the same disjoint historical windows per comparison. For each source board first use historical positions 1, 5, 9. If any of the three pair scores reaches 3 pp, use all nine source records for that board. This is retrospective access to an archive. It cannot establish prospective savings in acquiring that archive. Require a per-board link. Charge 3 or 9 distinct historical reads once per source board. Live charges include the whole reservation, at most 48 boards. Reuse the balanced interval width, move the center to the estimate and keep the interval within 0–100%.

Freeze lean48.py before scoring. Use the prior peak vote. Add one quarter of the mean matched core change clipped per board at ±0.1 pp. Restore the common record contribution using the historical power and high-score shares in the reservation. Mixture strength is 0.8 times the power ratio capped at one before multiplication. Clip the denominator below at 0.1 and the restored contribution to 0–1 pp. Screened carry-forward, the unshrunk paired difference, using all nine historical records with the same rule, and the absence of the core update are point controls. Include an alternative screen timing sensitivity check. Preserve both predecessors.

Design used the known original summaries, board distributions, candidate historical screens and archived assignments on 01–09, omission 04, 11–19 and omission 19. This is exploratory. Conditional draws may be generated before the freeze but no new test estimates enter the design.

## Evaluation

Run the 20 original windows, the two previously held combinations and two new combinations separately. The last two are record 01 or 02 with 04–10 and 20, both using 11–19 as reference. These share devices and records. No claim of independent hardware validation. Apply the existing four targets. For zero-based window i use seed 51007001 + i for 20,000 ordinary assignments. Retain all natural results and actual 48 stops. For 24 and 36 use 3,000 separate conditional assignments per cell. Follow native48_draw with base seeds 52007001 and 53007001. Never count conditional draws toward cost or natural frequencies.

Use equal cell means for absolute bias, RMSE and width. Require at least 95% observed coverage in every primary stop. Report one-sided Wilson lower bounds with Bonferroni correction per method and phase over all stops and separately over all natural cells. Use matched contrasts on signed error differences, sums and squared-error differences over the full family per phase and comparator. Preserve paired stop, width and invoice checks. Record exceptions and separate aggregate results from individual improvements.
