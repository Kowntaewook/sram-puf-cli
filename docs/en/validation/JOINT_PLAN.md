# Joint comparison of RMSE and target exceedance rates

[Validation plans](README.md) · [Korean edition](../../ko/validation/JOINT_PLAN.md) · [Original protocol](../../../validation/JOINT_PLAN.md)

The baseline commit is `a554738adcd91612372be054c289ab5cc97a3f7f`. Previous results and pilot simulations informed the rules. Freeze this document and the [candidate implementation](../../../src/joint_adjustment.py) before producing the tables. This exploratory study reuses existing data.

## Fixed sets

- Among the 340 synthetic conditions in the [baseline table](../../../results/round/main.csv), take rows where the previous `balanced` RMSE exceeds `midpoint` by more than 10⁻¹² percentage points (pp). Separate the seven from the earlier 62 and the other 22. Also track 23 with a higher exceedance rate alone. Keep panel, reference read count, transformation and target combinations fixed across seeds.
- Reproduce all 32 original and 340 synthetic conditions using previous seeds and counts. Repeat the same 372 at 20261222, with 50,000 trials each for the fixed 29 and 10,000 each elsewhere. Also compare the previous additional 224 and 168 transformations with their original seeds and counts.
- For new intensities transform nine-read scores as `x + a |x − μ|` around overall mean `μ`, restore the mean and set SD to `b` times the original. Use `a` of −0.15 and 0.30 and `b` of 0.65, 0.825 and 1.15. Log and exclude combinations outside [0, 200/3]. Use 10,000 assignments at 20261223 per target across four targets. These reuse existing chips.

## Inputs and candidates

- Keep the original balanced blocks of 12 boards and stops at 24, 36 and 48. Compare no correction, midpoint, the previous revision, scores-only candidate (`scores`) and assignment-aware candidate (`joint`) on identical paths. Keep the previous formula for 101 reads. Reserve the full evaluation mean for scoring.
- The primary `joint` candidate also requires assignments fixed before observing scores. In XMC2015 excluding first boot, position 1 has the highest mean among combinations containing a given position across the nine positions. Fix this position. Allow the new round correction only when the design index assigned that position matches the unique maximum rank contrast at stopping. Distinguish physical boot order from design index. Never reselect a favorable position on evaluation data.
- With weak signals partially incorporate scores near both quartiles into the mean. Weight round correction by rank, within-group residuals, overall range and lower deviation. Limit shifts for narrow ranges. Retain strong upper correction. Without assignments, `scores` uses stricter dispersion criteria and a smaller cap. These settings also contribute to the difference between candidates. Check both candidates' decisions and estimates after shifting original scores by 2 pp.

## Criteria and attribution

For the fixed 29, both subsets, originals and all synthetic conditions, equally average condition RMSEs and rates of absolute error strictly exceeding target. First check for reductions in both means. Classify individual conditions as gains on both, one gain with a tie, conflicting metrics, ties or regressions. Equal exceedance counts do not count as reductions. Track new losses outside the fixed set.

Compute Monte Carlo standard errors of paired differences in squared error and exceedance indicators. For the fixed 29, decompose previous-versus-midpoint squared error, underestimation and overestimation, and new and resolved exceedances by previous decision branch and stopping size. Attribution of observed losses does not establish causality. Overlapping paths prevent interpreting the number of conditions as independent repetitions.
