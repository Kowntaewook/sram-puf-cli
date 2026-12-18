# XMC follow-up for transfer coverage

[Validation plans](README.md) · [Korean edition](../../ko/validation/FOLD48_FOLLOWUP.md) · [Original protocol](../../../validation/FOLD48_FOLLOWUP.md)

The [first replay](../../../results/fold48/diagnosis.csv) under [4839744](FOLD48_PLAN.md) missed the pooled coverage goal in one transfer cell. For XMC2015 window 02, target 0.2 pp, 1,139,371 of 1,200,000 intervals covered (94.94758%). Of 60,629 misses, 60,625 were overestimates. The shared method passed 176/176. Keep these results. This amendment is informed by that failure.

For both training years add one 0.005 pp rounding step to the transfer radius only at the most precise target, 0.2 pp. Apply this to all 44 such cells. Leave all centers, training data, other radii, stops, reservations and costs unchanged. Do not use panel or window exceptions. The mean width cost over 176 cells is 0.0025 pp.

Freeze [the amendment](../../../src/fold48_buffer.py) and [follow-up](../../../src/fold48_followup.py) before replay. Compare original and amended transfer intervals on the same new assignments in all 176 cells. Reuse the previous batch sizes and conditional sampling plan with two new streams 20300111 and 20300121 and conditional seeds 20300131 and 20300141. Report both streams and pooled results separately from the first study. Require pooled observed coverage ≥95% in every cell, and report one-sided simultaneous Wilson lower bounds across 176 cells. This is a new randomization on the same two panels.
