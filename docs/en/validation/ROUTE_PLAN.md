# Selecting corrections from observed scores

[Validation plans](README.md) · [Korean edition](../../ko/validation/ROUTE_PLAN.md) · [Original protocol](../../../validation/ROUTE_PLAN.md)

Use the [splits](../../../results/compact/splits.csv) and [condition table](../../../results/compact/conditions.csv) at 708af6a. Exploration of `main`, reassignment 20270128 and additional bimodal XMC data informed the [selection rules](../../../src/route_adjustment.py). Reproduction of earlier tables diagnoses development results. Never retune rules on new evaluation seeds.

## Scope of changes

- Use existing final candidates for stops at 24 boards with recorded nine-read assignments. Count scores in the outer 10% at each end and in the bottom 25% of the observed minimum-to-maximum range, including boundaries. Exclude chip names, transformations, seeds, scoring means and future scores from selection.
- For `weak` with at least 15 scores across both ends, choose the same 20% shift toward the midrange as `dense`. For `tail` additionally require IQR at least half the full range.
- For `rounds` with standard error at least the default target of 0.4 percentage points (pp), choose the same midrange correction when the lower count is at least 16. With a lower count of at most 12 and first-round rank probability below 0.9, keep the previous `selector` estimate. Leave remaining cases and `trim`, `spread` and `dense` unchanged. Preserve target-specific margin and range checks.
- Among the 328 synthetic fixed-reference conditions at 20270128, freeze the eight where five rules introduced an RMSE loss against `transfer` absent with six rules. Check original errors and shift directions under both assignments, track the same conditions at new seeds and count new losses separately.

## Data and evaluation

1. Replay the existing 372 conditions including 16 at 101 reads and the 328 synthetic conditions at 20270128. All final selections for 101 reads must match previous output. Replay both references at 20270128. Check limits of 1/0 RMSE/rate losses against `transfer` for the historical 340, resolution of the fixed eight at 20270128 and the existing limits of 5/5.
2. Hold out XMC, STM32 and TalTech in turn. Reestimate four parameters from original panels of the remaining two families with equal family weights and no XMC2015. Compare existing holdout combinations with six rules using the same parameters. For the separate fixed-reference evaluation compare six rules and five without `weak` using the original XMC2015 reference. Use matching parameters for `transfer` in each comparison.
3. Run 20,000 trials per condition for 328 synthetic and 28 original conditions at 20270131, 156 asymmetric conditions at 20270201 and 144 additional distributions at 20270202. For sensitivity, standardize each original panel, apply `arctan(3z)`, restore the original mean and SD and run 20,000 trials each at 20270203. Exclude panels exceeding the physical score range.
4. For the new synthetic 328, require each family's mean RMSE and mean target exceedance rate to be no higher than with six rules. Compare similarly with the prior simplification. Weight conditions equally within families, then weight the three families equally. Count absolute errors strictly above target. Use numerical tolerance 10⁻¹². Also publish condition-level losses, new and resolved counts and jackknife standard errors over 20 blocks of common trial indices. Preserve read counts and stopping sizes.
5. All three families informed previous design. The holdout tests parameter estimation and transfer of fixed rules. New random draws and transformations reuse devices. Broad applicability and performance on new chips remain open. Keep the existing CLI.
