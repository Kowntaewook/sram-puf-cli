# Stopping bias and coverage on additional XMC startup windows

[Reports](README.md) · [Korean edition](../ko/tail48.md) · [Frozen plan](validation/TAIL48_PLAN.md) · [Cell diagnostics](../../results/tail48/diagnosis.csv) · [Comparison](../../results/tail48/summary.csv)

Absolute bias fell in **all 17 cells** flagged in the [previous study](center48.md). On the same new assignments, mean absolute bias fell **57.4% from 0.03082 to 0.01314 pp**. All ten previously failing windows and targets passed the existing tolerance test. Observed coverage in these ten cells remained below 95% at **94.666–94.862%**.

The target is the mean bit mismatch rate over every board and every pair of nine consecutive starts in a year and window. For each cell take the absolute value of the mean signed error of the audit center, then average cells equally. The original point estimate and stopping policy remain fixed. RMSE here also refers to the audit center.

## Why conditioning on the stop changes the bias

We fixed the 17 of 72 [historical stopping cells](../../results/center48/xmc.csv) where weighted had greater absolute bias than balanced. All five 24-board cases had negative bias. All twelve 36- and 48-board cases had positive bias. Three 48-board cases started negative and overshot into a larger positive error.

| Boards at stop | Cells | Mean F−A | Mean R | Previous absolute bias | Adjusted absolute bias |
|---|---:|---:|---:|---:|---:|
| 24 | 5 | −0.07336 | −0.10219 | 0.03081 | 0.01990 |
| 36 | 5 | +0.17053 | +0.19560 | 0.03285 | 0.00800 |
| 48 | 7 | +0.28105 | +0.33312 | 0.02939 | 0.01198 |

F averages the 36-pair scores on reserved boards, A is the previous median-based anchor and R is the weighted mean difference between the assigned triple and all pairs. The table uses new draws and percentage points. Early stopping selects paths with less dispersion in the assigned scores. R has zero expectation under random assignment before selection. Its conditional average changes with the stop. The changes in F−A and R did not cancel under the fixed coefficient and displacement limit.

For example, at 48 boards in XMC2016 window 08 with a 0.5 pp target, F−A averaged 0.50476 pp and R averaged 0.53994 pp. Bias went from −0.03038 with balanced to +0.04329 pp with weighted. Reducing movement in the central region brought this down to +0.01262 pp.

## Why ten additional cells missed

The same ten [additional cells](../../results/center48/extra.csv) failed again under weighted. For all four targets in XMC2016 windows 07 and 10, the population mean exceeded its median by 0.202 and 0.190 pp respectively. Intervals fell below the truth in 4.11–4.38% of draws. In XMC2015 window 02 at 0.2 and 0.3 pp the mean was 0.007 pp below the median. Intervals exceeded the truth in 4.48–4.84% of draws.

When B, the mean from 160 bit draws per board, was more than 75% of the half-width W away from F, the previous center skipped the inner adjustment. This occurred on **13.15%** of draws across the ten cells and accounted for **99.31%** of misses (1,330,945 of 1,340,234). Changing only the inner rule recovered none of the ten. The outer adjustment alone recovered all ten. Combining both raised coverage by 0.234–0.464 pp with paired Monte Carlo standard errors of 0.0051–0.0064 pp.

## Calculation and ablations

The [calculation](../../src/tail48_method.py) reuses the [previous](center48.md) median M, each board's all-pair mean y and its variance v over the 84 possible triples. Set S = F−A−0.7R and g = clip(2−2Σv / (1+Σ(y−M)²), −0.7, 1). Large within-board variance relative to the spread between boards lowers g.

- For |B−F| ≤ 0.75W, add the entry below to 0.7S, clip to ±0.75W and add to A. At 48 boards and 0.5 pp, replace the entire displacement by S/3 before clipping.
- For |B−F| > 0.75W, subtract 0.09(M−3.6) from the previous A+B−F. Keep half-width W in both cases.

| Stop and target (pp) | 0.2 | 0.3 | 0.4 | 0.5 |
|---|---:|---:|---:|---:|
| 24 | 0.024g | 0.018g | 0.019g | 0.009g |
| 36 | −0.009 | 0 | −0.045g | −0.055g |
| 48 | 0 | −0.019 | −0.019 | S/3 |

| Method | Absolute bias in 17 | Absolute bias in 72 | Passes in 10 | RMSE in 72 |
|---|---:|---:|---:|---:|
| balanced | 0.01967 | 0.03021 | 0/10 | 0.29222 |
| weighted | 0.03082 | 0.01815 | 0/10 | 0.26642 |
| core | 0.01389 | 0.01482 | 0/10 | 0.26733 |
| tail | 0.03042 | 0.01823 | 10/10 | 0.26627 |
| **adjusted** | **0.01314** | **0.01463** | **10/10** | **0.26718** |

Core and tail apply the inner and outer change separately. Adjusted applies both. All 17 improved on each seed. Across 72 stops absolute bias fell 19.4%. The 24 unconditional cells improved from 0.01432 to 0.01360 pp and the 24 early cells from 0.01587 to 0.01465 pp.

## Costs and limits of the result

- **Regressions.** All 72 beat balanced on absolute bias. In the other 55, 28 worsened versus weighted, raising their mean from 0.01424 to 0.01509 pp. The largest increase was 0.03893 pp for XMC2015 window 04 at 0.5 pp and 36 boards. Mean RMSE across 72 rose from 0.26642 to 0.26718 pp. Mean absolute bias across [56 additional cells](../../results/tail48/extra.csv) rose from 0.02059 to 0.02072 pp.
- **Decision rule.** The full two-sided 95% Wilson interval for pooled simulated coverage must lie within 94.5–95.5%. Invalid intervals count as misses and none occurred. [Primary decisions](../../results/tail48/xmc.csv) passed in 24/24 overall, 24/24 early and 72/72 by stop. Observed coverage by stop ranged from 94.610 to 95.405%, with 15 below 95%. Additional overall passes increased from 46/56 to 56/56. Of these 56, 22 were below 95%. All ten recovered cells had Wilson upper limits below 95%.
- **Sparse stops.** [Ordinary draws](../../results/tail48/ordinary.csv) alone passed 68/72. Replacing only the six prespecified 0.5 pp, 48-board cells with [conditional draws](../../results/tail48/rare.csv) gave 69/72 and 71/72 by seed. XMC2015 window 04 at 0.2 pp and 36 boards narrowly passed with lower limits of 94.4320 and 94.4903% separately and 94.5051% pooled.
- **Uncertainty.** The [diagnostic table](../../results/tail48/diagnosis.csv) subtracts adjusted absolute bias from weighted absolute bias. Add the two margins of the Bonferroni-adjusted, two-sided 95% normal approximations to signed bias over 72 cells and two methods to bound each gain conservatively. All 17 lower bounds were positive. In the other 55, 22 upper bounds were negative. Separate families cover the 24 overall, 24 early and 56 additional cells. Paired standard errors refer to changes in signed bias and coverage. All uncertainty here concerns reassignment on the same data.
- **Acquisition and width.** Mean width across the 24 overall cells stayed at 1.137 pp, with at most 48 boards. [Costs](../../results/tail48/budget.csv) on the first 1,250 allocations of each main batch of 200,000 were unchanged. Relative to fixed46, XMC2016 mean added cost fell from 630,674 to 85,792 KRW (86.40%). XMC2015 mean added starts fell from 1,181.59 to 195.77. The earlier design supplies these savings under [assumed prices](../../cost_inputs.json). Computation is excluded.
- **Year dependence.** In a [post hoc check](../../results/tail48/levels.csv), before conditioning on the stop or outer branch, the probability of M exceeding 3.6% was at least 98.984% in XMC2015 and at most 3.694% in XMC2016. For each possible pair of middle ranks in an even sample, count the ways of choosing equal numbers below and above the pair. The median can distinguish the years without an explicit year label. Coefficients were developed on these boards and windows. The evidence covers reassignment on these finite populations only.

## CLI and reproduction

Use the [existing input format](center48.md) and [synthetic example](../../examples/center48.json). Plan board order, triples and bit draws before acquisition. For recorded data use the original assignment. Targets 0.5, 0.4, 0.3 and 0.2 pp require nine records on the first 24, 24, 30 and 36 boards respectively, even after early stopping.

```sh
python3 src/tail48.py --group focus17
python3 src/tail48.py --group stops
python3 src/tail48.py --group extra
python3 src/tail48.py --view diagnosis --group miss10
python3 src/tail48.py --view diagnosis --focus --format csv
python3 src/tail48.py --view xmc --stop 48 --method adjusted
python3 src/tail48.py --view ordinary --target-rmse 0.5 --stop 48 --method adjusted
python3 src/tail48.py --view budget
python3 src/tail48.py --view levels --chip XMC2016_block_07
python3 src/tail48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/tail48.py --schedule --total 143 --target-rmse 0.5 --seed 42 --addresses 1308000 --format csv
python3 src/tail48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24
```

To rebuild the aggregates, use the [research environment](../../README.md) and a C++17 compiler. Commit cec874c froze the method and plan. Seeds 20290111 and 20290121 supply 1,200,000 allocations per year and window each, with separate batches for additional windows. The previous additional runs used 200,000 per seed, so we reran all baselines on the same larger samples. The first 90,000 accepted allocations for each conditional seed (20290131 and 20290141) stay separate from overall, early and cost calculations.

```sh
python3.12 -B src/tail48_study.py ordinary --workers 2
python3.12 -B src/tail48_study.py rare --workers 2
python3.12 -B src/tail48_study.py extra --workers 2
python3.12 -B src/tail48_report.py
python3.12 -B -m unittest discover -s tests -p test_tail48.py
```
