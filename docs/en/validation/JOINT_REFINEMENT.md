# Follow-up comparison by stopping size

[Validation plans](README.md) · [Korean edition](../../ko/validation/JOINT_REFINEMENT.md) · [Original protocol](../../../validation/JOINT_REFINEMENT.md)

Results from 18.8 million trials under the [initial plan](JOINT_PLAN.md) informed the [second candidate](../../../src/joint_refinement.py). Check all first-run results against the [hash list](../../../validation/joint_first.sha256) and retain first-candidate RMSE and exceedance rates in the final tables. Separate explored conditions from additional validation conditions.

- Across the fixed 29, first-candidate mean condition RMSE and mean exceedance rate were 0.081676 percentage points (pp) and 1.119034%. Both means fell against the previous method for the existing seven and new 22. For the new 22 the mean rate of 0.876818% still exceeded midpoint's 0.874545%.
- For RF m4_a at doubled SD and target 0.2 pp, mean errors at 24, 36 and 48 boards were −0.05073, +0.05296 and +0.08711 pp. For samples with at least 36 boards meeting the standard-error criterion and no separate tail correction, blend in the trimmed mean when one extreme is distant and the two tails are asymmetric.
- For P6 lower expansion at 0.4 pp, RMSE exceeded midpoint by only +0.000005 pp, yet rank-driven overcorrection remained. If the full range is under five historical IQRs, cap the extra round shift from the base formula at 2–4 standard errors according to rank contrast. Apply both changes with or without assignments. Keep 101 reads unchanged.
- Repeat the full first plan on matching paths. Add 32 original and 340 synthetic conditions at 20261224 with 50,000 trials each for the fixed 29 and 10,000 each otherwise. At 20261225 combine coefficients −0.275 and 0.08 with SD multipliers 0.8 and 1.075, testing eligible nine-read data under the first plan's range criterion for 10,000 trials per target across four targets. Interpret in light of chip reuse and design changes after inspection of previous results.
