# Additional check without first-round reinforcement

[Validation plans](README.md) · [Korean edition](../../ko/validation/RESIDUAL_CHECK.md) · [Original protocol](../../../validation/RESIDUAL_CHECK.md)

Keep the [main plan's](RESIDUAL_PLAN.md) frozen code and results at 20270218 and 20270219. Applying all three rules improved both means under the fixed XMC2015 reference but added one exceedance-rate loss among the historical 340 for RF m4_a, `reverse`, target 0.4 percentage points. Mean STM32 RMSE also rose slightly in the primary assignment. Among three prespecified ablations, `without_first_gain` avoided both issues with smaller improvements in the fixed-reference means.

After this observation, compare the selected ablation and all three rules with `margin` and the earlier `shape` at additional seed 20270224. Keep thresholds, evaluation methods and condition lists fixed. Run 20,000 trials per condition for 328 fixed-reference and 328 holdout conditions. The ablation reverts only `first_gain` to the previous decision. Check reductions in both fixed-reference means, preservation of holdout gains, recurrence of the previous five failures and condition-level regressions overall. Treat this as a repeatability check after retrospective selection. It reuses the same chips.
