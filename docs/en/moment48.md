# Joint reduction of absolute bias and RMSE after stopping on XMC

[Reports](README.md) · [Korean edition](../ko/moment48.md) · [Frozen plan](validation/MOMENT48_PLAN.md) · [Historical decomposition](../../results/moment48/historical.csv) · [Paired diagnostics](../../results/moment48/diagnosis.csv)

Both absolute bias and RMSE fell in **all 28 cells** where absolute bias had increased in the [last experiment](tail48.md). On the same assignments, mean absolute bias in these cells fell 66.8% from 0.01948 to 0.00647 pp. Mean RMSE fell 52.3% from 0.26864 to 0.12801 pp. The two measures improved at every one of the 72 exact stops for each seed and in the pooled results.

These estimates come from **new assignments on XMC frames used in calibration**. Refitting without the evaluation year increased bias. The rule describes performance on these finite populations. Transport to other devices remains unverified.

## What drove the 28 regressions and the increase in RMSE?

We fixed the 28 cells with higher absolute bias for adjusted than weighted in the [024eaa8 results](../../results/tail48/xmc.csv). Ten stopped at 24 boards, nine at 36 and nine at 48. RMSE increased in 26 of the 28. We evaluated the interval center while keeping the original point policy and stop. The reference averages bit mismatch rates across all boards of the given year and all 36 pairs of nine consecutive starts.

- The inner adjustment alone increased absolute bias in 24 of 28. It usually raised the center at 24 and lowered it for some targets at 36, including cases that needed the opposite change. The largest increase occurred in XMC2015 window 04 at 0.5 pp and 36 boards. Bias moved from −0.00377 to −0.03999 pp with only the inner change and to −0.04271 pp with both changes.
- MSE equals the sum of error variance and squared bias. Of the 0.001321 pp² increase across the 28, variance accounted for 0.000983 (**74.4%**) and squared bias for 0.000338. Decomposing the same increase by intervention gives +0.001370 pp² from the inner change and −0.000049 pp² from the outer change. They act on disjoint draws so their contributions add.
- RMSE increased in 64 of the 72 stops. Average squared bias fell by 0.000157 pp² but variance rose by 0.000602 pp². Variance fell in only the six 0.5 pp, 48-board cases that limited the inner displacement to S/3. It increased in the other 66.

## Calculation

The [input contract](center48.md) stays fixed. Each reserved board supplies its 36-pair mean, the score of its assigned triple and the distribution over all 84 triples. The calculator still checks the 160 bit draws. Their random counts have no influence on the new center once the full records and assignments are available.

The [new center](../../src/moment48_method.py) adds a weighted sum of 42 terms to M, the median of board means. The terms include stop and target, between-board spread, assigned triple deviations and the spread and asymmetry of each board's triple scores. One coefficient vector serves all years and windows. A common shift in all pair rates shifts the center by the same amount. The half-width is 90% of the previous half-width.

In [calibration](../../src/moment48_fit.py), c indexes 72 stop cells and 56 additional overall cells, x contains observable terms, and μ is the frame reference. The objective penalizes squared mean error by cell, average squared error by draw and coefficient magnitude.

$$
e=M+\beta^\top x-\mu,\quad z=(M-\mu,x^\top)^\top,\quad b=(1,\beta^\top)^\top,
\quad Q=\operatorname{mean}_c E_c[zz^\top].
$$

$$
\min_\beta\ \operatorname{mean}_c\left[w_c(E_c[e])^2\right]
+0.017\,b^\top\left[Q+0.0005\operatorname{diag}(\operatorname{diag}(Q))\right]b.
$$

For stops, `w = max(1, 0.035 / max(0.0004, |previous bias|))²` gives greater weight to cells with small prior bias. Additional cells receive weight 1. Fitting used six primary batches and the first additional batch from 20290111, plus 45,000 conditional allocations per frame from 20290131. [Coefficients](../../src/moment48.json) depend on the reference means and past results from these populations. The live calculation takes no reference value.

## Paired results

Take the absolute value of the mean signed error within each cell. Compute RMSE within each cell too, then average each metric with equal weights across cells. Units are percentage points.

| Method | Absolute bias in 28 | RMSE in 28 | Absolute bias in 72 | RMSE in 72 |
|---|---:|---:|---:|---:|
| weighted | 0.01002 | 0.26627 | 0.01814 | 0.26638 |
| adjusted | 0.01948 | 0.26864 | 0.01478 | 0.26715 |
| deterministic | 0.01830 | 0.18155 | 0.01460 | 0.18042 |
| **joint** | **0.00647** | **0.12801** | **0.00508** | **0.13109** |
| omit_year | 0.05993 | 0.11495 | 0.07011 | 0.12399 |
| omit_window | 0.03901 | 0.15164 | 0.05033 | 0.15510 |

- The immediate comparator is adjusted. Against the earlier weighted method, absolute bias fell in 17 of the 28. Across all 72 stops mean absolute bias fell 65.7% and mean RMSE fell 50.9% versus adjusted.
- Deterministic substitutes the complete pair mean F for the bit sample mean B in adjusted at the original width. This alone passed the coverage floor in all 176 checks. Joint reduced width by 10% and further reduced RMSE in 170 of 176 checks versus deterministic. The old bit sampling variance term remains in the width calculation.
- Omit_year and omit_window refit without the evaluation year or without the same window in both years. Mean absolute bias across 72 stops rose to 0.07011 and 0.05033 pp respectively, worse than adjusted. Minimum observed coverage across 176 checks was still 96.522% and 95.865%, respectively. High coverage can coexist with substantial bias. All windows had been explored during development, so these comparisons measure sensitivity.
- In the [paired diagnostics](../../results/moment48/diagnosis.csv), RMSE fell in all 176 cells and both measures fell in 154 versus adjusted. Absolute bias increased in one early cell and 21 additional cells. The largest increase occurred in XMC2016 window 07 at 0.2 pp, from 0.02818 to 0.05975 pp. Across the 56 additional cells mean absolute bias fell from 0.02071 to 0.01781 pp and mean RMSE from 0.27193 to 0.14620 pp.

## Observed coverage and uncertainty

| Scope | Previous ≥95% | Joint ≥95% | Minimum observed | Minimum simultaneous lower bound |
|---|---:|---:|---:|---:|
| Overall | 19/24 | 24/24 | 98.278% | 98.249% |
| Early | 19/24 | 24/24 | 98.119% | 98.087% |
| By stop | 59/72 | 72/72 | 97.939% | 97.901% |
| Additional overall | 35/56 | 56/56 | 97.588% | 97.553% |

In the [summary](../../results/moment48/summary.csv), observed95, lower95 and simultaneous95 count cells reaching 95% by observed coverage, individual two-sided 95% Wilson lower bound and one-sided Wilson lower bound with significance 0.05/176 per cell within each method. Invalid intervals count as misses and none occurred. All 176 simultaneous limits passed on each seed individually. Cells overlap. The limits approximate Monte Carlo uncertainty from reassignment.

**The previous proximity check, near, passed in 0/176 cells.** Adjusted passed 175/176 on the new assignments. All joint cells exceeded the upper edge of the former 94.5–95.5% band. Coverage met the requested floor and was conservative relative to nominal 95%. The width has no claim to optimality.

Two-sided 95% Bonferroni normal approximations cover signed biases for 176 cells and two methods. Adding both margins gives a conservative range for absolute bias reduction. Its lower bound was positive in 25 of 28 and 59 of 72 cells. Of 22 regressions, 20 had negative upper bounds. Paired standard errors are provided separately for changes in signed bias and MSE.

## Costs and reproduction

- The union of the reservation and stopping requests stayed within 48 boards. Mean width over the 24 overall cells fell from 1.137 to 1.023 pp. [Costs](../../results/moment48/budget.csv) on the first 1,250 allocations per primary batch matched adjusted. Against fixed46, mean XMC2016 added cost fell from 629,468 to 85,547 KRW (86.41%). Mean additional XMC2015 starts fell from 1,183.20 to 196.37. These savings come from the previous design under [assumed prices](../../cost_inputs.json) and exclude training and computation.
- Commit e0ccfa0 froze the plan and calculation. Seeds 20290211 and 20290221 supplied 1,200,000 draws each per year and window, batches 0–5 for main and 6–11 for [additional windows](../../results/moment48/extra.csv). [Ordinary draws](../../results/moment48/ordinary.csv) alone also reached 95% in all 72 stops. [Primary decisions](../../results/moment48/xmc.csv) replaced only the six preselected 0.5 pp, 48-board stops with 90,000 [conditional draws](../../results/moment48/rare.csv) per seed (20290231 and 20290241). These never entered overall, early or cost totals.

Reports and the [synthetic example](../../examples/center48.json) require only the Python standard library. For recorded data supply the original assignments made before measurement and the actual stop.

```sh
python3 src/moment48.py --group focus28
python3 src/moment48.py --group stops
python3 src/moment48.py --group total --sample confirm
python3 src/moment48.py --group extra
python3 src/moment48.py --view historical --focus --format csv
python3 src/moment48.py --view diagnosis --focus
python3 src/moment48.py --view xmc --method joint --stop 36
python3 src/moment48.py --view ordinary --method joint --target-rmse 0.5 --stop 48
python3 src/moment48.py --view extra --method omit_window
python3 src/moment48.py --view budget
python3 src/moment48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/moment48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24
```

Use the [research environment](../../README.md) and a C++17 compiler to regenerate the tables. The first command compares a refit with the frozen coefficients.

```sh
python3.12 -B src/moment48_fit.py --check --workers 2
python3.12 -B src/moment48_study.py ordinary --workers 2
python3.12 -B src/moment48_study.py rare --workers 2
python3.12 -B src/moment48_study.py extra --workers 2
python3.12 -B src/moment48_report.py
python3.12 -B -m unittest discover -s tests -p test_moment48.py
```
