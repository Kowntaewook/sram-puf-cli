# Reducing interval center bias on consecutive XMC starts

[Reports](README.md) · [Korean edition](../ko/center48.md) · [Locked plan](validation/CENTER48_PLAN.md) · [Decomposition and comparison for 24 cells](../../results/center48/diagnosis.csv)

We retained the 20 cells where absolute bias had risen in the [previous study](balance48.md). Both new seeds showed lower absolute bias than the previous method in all 20 and in the other four cells. Pooling the seeds, **the mean across the 20 fell 54.9% from 0.03236 to 0.01459 pp**. Across all 24 the mean fell from 0.03055 to 0.01433 pp. Eight cells still had greater absolute bias than the earlier nearby rule.

The target is the mean mismatch rate across all boards and all 36 pairs of nine records in the given year and window. For each cell we take the absolute value of the mean signed center error. We then average these values with equal weight across cells. The original point policy and stopping rule stay fixed. RMSE here measures error in the audit interval center.

## Why bias rose

The original failures included all 12 XMC2015 cells. On XMC2016 they included all four targets in window 04, targets 0.2 and 0.3 pp in 08, and 0.4 and 0.5 pp in 11. Windows 04, 08 and 11 cover consecutive starts 29–37, 65–73 and 92–100 respectively.

- The previous method adjusts a sample median for its level, the target and a stop at 24 boards. The median limits the influence of high scores, but changes in the right tail can alter the mean independently.
- At the XMC2015 target of 0.5 pp, the population mean minus the expected sample median was 0.13085 pp in window 04 and 0.03069 pp in 11. The level adjustments were very similar at 0.06903 and 0.06899 pp. With the other corrections included, the final biases had opposite signs at −0.05836 and +0.04206 pp.
- Removing the random bit fluctuation changed historical mean absolute bias from 0.03053 to 0.03051 pp. The [diagnostic table](../../results/center48/diagnosis.csv) recovers the mean sample median from the historical anchor and frequency of stopping at 24. Add `level_offset`, `target_offset`, `stop_offset` and `bit_residual`, then subtract `mean_minus_median` to recover `previous_balanced`.

## How the weighted correction works

For each of the first $n$ reserved boards, let $y_i$ denote the 36-pair mean, $X_i$ the three-pair score on the originally assigned triple and $v_i$ the population variance of all 84 possible triple scores. Let $M$ and $F$ denote the median and mean of the $y_i$. Keep the [previous rule's](balance48.md) median-based anchor $A$, half-width $W$ and sampled mean $B$ over 160 bit draws per board. Rates are in percentage points. The [new interval](../../src/center48_method.py) is $C\pm W$.

$$
w_i=\operatorname{clip}\left(\frac{(y_i-M)^2}{1+v_i},0.3,3\right),
\quad R=\frac1n\sum_i w_i(X_i-y_i).
$$

$$
C=A+\begin{cases}
\operatorname{clip}\left(\frac23(F-A-0.7R),-0.75W,0.75W\right)& |B-F|\le0.75W,\\
B-F&\text{otherwise}.
\end{cases}
$$

Paths that continue after large triple scores tend to have high prefix means. Subtracting a weighted difference between the assigned and full scores attenuates this upward movement. Boards further from the median with less variation across triples receive more weight. For a fixed set of prefix boards before conditioning on stopping, random position assignment gives $R$ expectation zero. Selection and clipping preclude an unbiasedness guarantee.

On paths where the center can move, both centers lie within $0.75W$ of $A$. Both intervals therefore cover whenever the reference lies within $W/4$ of $A$. Coverage can change outside that region. We selected the coefficients through pilots on both years.

## Mean absolute bias on matched allocations in pp

| Method | Prior 20 | All 24 | Early | 24 boards | 36 boards | 48 boards |
|---|---:|---:|---:|---:|---:|---:|
| nearby | 0.01511 | 0.01718 | 0.02395 | 0.02879 | 0.02683 | 0.08256 |
| balanced | 0.03236 | 0.03055 | 0.03067 | 0.03078 | 0.03007 | 0.03005 |
| plain | 0.01424 | 0.01291 | 0.02553 | 0.03643 | 0.07560 | 0.13194 |
| uniform | 0.01446 | 0.01332 | 0.01654 | 0.02079 | 0.03160 | 0.04445 |
| **weighted** | **0.01459** | **0.01433** | **0.01588** | **0.01731** | **0.01894** | **0.01860** |

The `plain` rule sets $R=0$ and `uniform` sets $w_i=1$. In the [comparison](../../results/center48/summary.csv) plain had the lowest overall bias but reached 0.13194 pp at 48 boards. The weighted rule reduced the mean for each stopping count. Across the 72 individual stops **55 improved and 17 worsened**. Across the 24 overall cells audit RMSE fell from 0.28914 to 0.26719 pp. At 0.2 pp in XMC2016 window 08, RMSE rose slightly at 24 boards and in the early subset that includes that stop.

## Coverage, costs and limitations

- The [primary evaluation](../../results/center48/xmc.csv) requires the entire two-sided 95% Wilson interval for simulated coverage to lie in 94.5–95.5%. The new rule passed 24/24 overall, 24/24 early and 72/72 by stop. Observed stop coverage ranged from 94.764% to 95.255%, with 12 below 95%. Invalid intervals count as misses. None occurred.
- The [ordinary allocations](../../results/center48/ordinary.csv) used 1.2 million draws per year, window and seed (20281211 and 20281221), passing 67/72 by stop. For the six 0.5 pp / 48 cells only, a [conditional replay](../../results/center48/rare.csv) used the first 90,000 draws per seed (20281231 and 20281241) continuing past both earlier checks. These draws never enter overall, early or cost results.
- `bias_delta_mcse_pp` measures Monte Carlo uncertainty of the **signed** bias difference against balanced. Coverage changes and gained or lost hits use nearby as reference. For approximate 95% simultaneous intervals on absolute bias reductions, we used Bonferroni-adjusted normal intervals on 24 × 2 signed means and added the two margins per cell. All 24 lower bounds were positive. This uncertainty concerns reallocation on the same data.
- [Costs](../../results/center48/budget.csv) and mean width of 1.137 pp matched balanced. No allocation exceeded 48 boards. We checked invoices and record requests on the first 1,250 draws of each batch of 200,000. Relative to fixed46, mean additional cost on XMC2016 fell 86.29% from ₩632,628 to ₩86,720. The existing acquisition plan delivers these savings under [modeled prices](../../cost_inputs.json). XMC2015 uses boot cycles. Costs exclude computation.
- The [additional check](../../results/center48/extra.csv) used 200,000 draws per seed for each target in seven other windows of the same two years. Overall passes rose from 42/56 to 46/56 and mean absolute bias fell from 0.03996 to 0.02057 pp. All targets in XMC2016 windows 07 and 10 and targets 0.2 and 0.3 pp in XMC2015 window 02 still missed. These windows were inspected during exploration and share boards. Transfer to new devices remains untested.

## CLI and reproduction

Before acquisition generate board order and triple assignments, then generate bit draws using the same seed. For existing data use the actual assignments. In the [synthetic input](../../examples/center48.json), `prefix` contains the 36 pair percentages in lexicographic position order for each reserved board. Reserve 24, 24, 30 or 36 boards at targets 0.5, 0.4, 0.3 or 0.2 pp respectively. Supply the three originally assigned one-based positions in `triple` and the count out of 160 in `mismatches`. For stops beyond the prefix supply subsequent triple scores in order in `continuation_pct`. Otherwise use an empty array. The full reserved prefix is required even if stopping comes earlier.

```sh
python3 src/center48.py --group focus20
python3 src/center48.py --view diagnosis --focus
python3 src/center48.py --view xmc --method weighted --stop 48
python3 src/center48.py --view ordinary --method weighted --target-rmse 0.5 --stop 48
python3 src/center48.py --view rare --method weighted
python3 src/center48.py --view extra --method weighted --chip XMC2016_block_07
python3 src/center48.py --view budget
python3 src/center48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/center48.py --schedule --total 143 --target-rmse 0.5 --seed 42 --addresses 1308000 --format csv
python3 src/center48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24
```

Full regeneration uses the [research environment](../../README.md) and a C++17 compiler. These commands replace their respective aggregate tables.

```sh
python3.12 -B src/center48_study.py ordinary --workers 4
python3.12 -B src/center48_study.py rare --workers 3
python3.12 -B src/center48_study.py extra --workers 2
python3.12 -B src/center48_report.py
python3.12 -B -m unittest discover -s tests -p test_center48.py
```
