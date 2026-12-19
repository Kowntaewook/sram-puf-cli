# Follow-up on removal of upper scores

[Plans](README.md) · [Korean](../../ko/validation/SHIFT48_FOLLOWUP.md) · [Original plan](../../../validation/SHIFT48_FOLLOWUP.md)

The [initial check](SHIFT48_MIXTURE.md) passed observed coverage in all 168 cells. Under upper20, mean absolute bias increased and a 36-chip cell reached only 94.49% on the adjusted lower limit. Preserve those results. Freeze the exploratory tilt formula and [follow-up replay](../../../src/shift48_mixture.py) before drawing new assignments.

[Fit](../../../src/shift48_pilot.py) only on the same three original development scenarios. Add a response to the observed share from 6% to below 9% and interactions with the stopping plan. Penalize deviations in three slopes and keep the mix width and sampling costs. The first seven scenarios informed the design. Add mixed20, removing ten chips below 1% and ten from 6% to below 9% in the first window and applying the same removal in the second.

Repeat the previous sampling and analysis plan with seeds 20302311 and 20302321 plus 20 times the zero-based composition index. Compare partial, mix and tilt on identical draws in all eight scenarios. Require no more than 48 chips and 95% empirical coverage in every pooled stop cell. Report the 24-cell adjusted lower limits by composition and both metrics under ordinary and equal stop weights. Treat changes as exploratory even for new removals of known chips.
