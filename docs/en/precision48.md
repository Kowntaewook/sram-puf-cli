# Narrower intervals on the same 48-board budget

[Experiment reports](README.md) · [Korean edition](../ko/precision48.md) · [Previous audit](portable48.md) · [Results](../../results/precision48/)

**Choose the audit before sampling.** For XMC2016, `stable512` gives the narrowest mean interval among the methods that passed all four overall and four early checks in the follow-up. If performance at each stopping count matters, `staged` reduced width by 38.0% and passed 11 of 12 checks in a separate eight-million-allocation replay. Only `stable40` among the revisions passed all overall and early checks in both years. For the ten-board UNO temperature sweep, `distinct` reached 95.31% coverage with 61.4% narrower intervals. Each recommendation is limited to the studied conditions.

The target is the mean mismatch percentage over all boards and all 36 pairs of nine fixed records. Coverage counts how often the interval contains that reference. A pass requires the entire 95% Wilson interval for simulated coverage to lie in 94.5–95.5%. It allows coverage slightly below 95%. Zero-width trials count as misses. Results are per condition. The four targets share random allocations. The original point estimate and 24/36/48 stopping decision stay fixed. All RMSEs below describe the separate audit estimate.

## Why the XMC interval widened

The previous 46-board audit used seven positions per board. The cheaper `lean` plan reserved nine positions on only 24, 24, 30 or 36 boards at targets 0.5, 0.4, 0.3 or 0.2 pp. It then made just 48, 48, 32 or 32 random bit comparisons per board. A smaller board sample increases sampling variance. Drawing very few bits from the retained records added most of the uncertainty.

For full board means $y_i$ in percent and $h^2=1/n-1/N$, the unconditional variance of the raw audit mean is $h^2 S_y^2 + \overline{y_i(100-y_i)}/(nm)$ with $m$ independent uniform pair and address draws per board. The second term accounts for **82.5%, 88.2% and 88.7%** at 24, 30 and 36 boards respectively. This calculation describes the variance before conditioning on a stop. It does not decompose interval width linearly. [Variance components](../../results/precision48/variance.csv)

Using all bits with the earlier Cornish–Fisher formula gave 1.196 pp mean width and failed all four early checks. Using 512 comparisons with the old formula also failed all four. Small observed spreads tend to coincide with low sample means on this skewed panel. Early stopping selects low-spread samples. A narrow symmetric allowance around those observations can miss the upper tail.

## Which change helped

Use the same nine records per audit board. Let $s$ be the sample SD of their full 36-pair means and $a$ their median divided by three. With $B_m$ the mean percentage from the random draws, use

$$C = B_m - h(n/24)(s-a),\qquad W = 1.959964\sqrt{[h(na+(36-n)s)/48]^2 + \overline{y_i(100-y_i)}/(nm)}.$$

Report $C\pm W$. A low observed spread raises the center. The median term keeps the scale from collapsing. These are empirical choices informed by both campaigns. No reference mean or fitted panel table enters the calculator. The randomized part remains important. Dropping it entirely (`limit`) yielded 0.634 pp width and passed only two early checks. [First plan](validation/PRECISION48_PLAN.md) · [Ablations](../../results/precision48/xmc.csv) · [First costs](../../results/precision48/cost.csv)

The [follow-up](validation/PRECISION48_FOLLOWUP.md) compares a fixed 512 or 40 draws with `staged`, which uses 512 at the first stop and 40 after continuation. Extra sampling noise after continuation reduces sensitivity to a misspecified spread correction. The resulting intervals are wider than those from 512 draws. The [comparison](../../results/precision48/follow_xmc.csv) uses one million XMC2016 assignments. Width and RMSE are equal-weight averages of the four overall results.

| Method | Width (pp) | Audit RMSE (pp) | Overall | Early | Exact stop |
|---|---:|---:|---:|---:|---:|
| fixed46 | 0.911 | 0.194 | 4/4 | 1/4 | 0/12 |
| lean | 2.701 | 0.646 | 4/4 | 4/4 | 5/12 |
| stable512 | 0.909 | 0.232 | 4/4 | 4/4 | 6/12 |
| stable40 | 2.410 | 0.614 | 4/4 | 4/4 | 10/12 |
| staged | 1.674 | 0.468 | 4/4 | 4/4 | 10/12 |

**Acquisition cost.** The [request union](../../results/precision48/follow_cost.csv) is identical for lean and every revision. The peak was 48 boards. Relative to fixed46, mean added charges fell from ₩503,941 to ₩64,699 (87.16%) and total charges from ₩1,934,272 to ₩1,495,030 (22.71%). The earlier 87.31% figure used other random assignments. Both new and old low-cost procedures have exactly the same bill on any shared assignment. Each seed prices the first 5,000 qualifying assignments per stratum, or all if fewer. Stopping at 24 still requires 30 or 36 audit boards at the two tightest targets. Reading and retaining nine records must be planned in advance. Computing all pair scores adds work outside the [price model](../../cost_inputs.json).

**Reverse year.** On XMC2015 the overall, early and exact counts were 4/4, 4/4 and 7/12 for lean, 4/4, 4/4 and 9/12 for stable40, 3/4, 2/4 and 1/12 for stable512, and 2/4, 1/4 and 5/12 for staged. The staged early coverage at 0.2 pp reached 96.57%. Boards partly overlap across years. Leave the other hardware protocols unchanged.

## Independent allocations for the two borderline cells

At one million assignments, staged missed at 0.5 pp and 48 boards (Wilson lower bound 94.3765%) and 0.2 pp and 36 boards (upper bound 95.5013%). We kept the rules fixed and ran a [separate eight-million-assignment replay](../../results/precision48/repeat.csv) for all cells. The second case passed. The first covered 94.5399% of 798,526 allocations, with Wilson bounds of **94.4899–94.5896%**, still outside the acceptance range. The table gives staged coverage and unconditional width. Early combines 24 and 36.

| Target (pp) | Width (pp) | Overall | Early | 24 | 36 | 48 |
|---|---:|---:|---:|---:|---:|---:|
| 0.5 | 1.492 | 95.042% | 95.098% | 95.117% | 95.033% | **94.540%** |
| 0.4 | 1.698 | 94.863% | 94.855% | 94.778% | 95.143% | 94.884% |
| 0.3 | 1.752 | 95.043% | 95.061% | 94.984% | 95.289% | 95.022% |
| 0.2 | 1.755 | 95.052% | 94.947% | 94.915% | 95.123% | 95.102% |

Mean width changed from 2.701 to 1.674 pp, RMSE from 0.647 to 0.468 pp and exact passes from 5/12 to 11/12. This repeat uses new allocations on the same hardware. It stays separate from the follow-up.

## Why UNO missed at varying temperatures

The [historical replay](../../results/precision48/exposure.csv) reproduced 544,987 hits in 600,000 trials. On one board, the eight pairs containing −11°C scored 40.50–47.91%, against 2.82–20.15% for the other 28 pairs. That board accounted for 55.70% of the within-board variance summed across ten boards. Three random draws missed all eight pairs with probability $(7/9)^3=47.05\%$. Coverage was 84.18% when none appeared and 99.63% when exactly one appeared. The panel-wide bias was near zero because opposite errors canceled. The [diagnosis](../../results/precision48/diagnosis.csv) cannot identify a physical fault.

Reserve the two coldest records $A,B$ on every board. Select a uniform pair $i,j$ from the remaining seven levels. Use the complete pair percentages to estimate the board mean as

$$Y=[D_{AB}+3.5(D_{Ai}+D_{Aj}+D_{Bi}+D_{Bj})+21D_{ij}]/36.$$

These weights invert inclusion probabilities of 1, 2/7 and 1/21. Uniformly select five distinct boards to take a second draw. Average draws within boards before averaging the ten boards. With $k=5$ and within-board differences $d$, use $t_{5,0.975}$ and variance $(10f-k/2)\sum d^2/(200k)$. For cold2 draw with replacement and set $f=1$. For distinct exclude the first pair and use $f=20/21$. The variance estimator averages over random board selection. A t interval is approximate.

The [first trial](../../results/precision48/uno.csv) gave cold2 94.811% coverage and one zero-variance miss. In the [follow-up](../../results/precision48/follow_uno.csv), each method had 600,000 trials per grid. The table shows the original temperature grid. Sample3 uses three pairs per board and 128 bit draws per pair. Full3 reuses those pairs and scores every bit. Anchor designs draw new records. Their hit changes compare independently randomized plans. Each board and temperature counts once even when reused.

| Method | Coverage | Wilson bounds | Width (pp) | RMSE (pp) | Mean records |
|---|---:|---:|---:|---:|---:|
| sample3 | 90.786% | 90.712–90.859% | 5.360 | 1.332 | 47.650 |
| full3 | 89.857% | 89.780–89.933% | 5.003 | 1.250 | 47.650 |
| cold2 | 94.920% | 94.864–94.976% | 2.079 | 0.424 | 47.144 |
| distinct | 95.306% | 95.252–95.359% | 2.067 | 0.421 | 47.502 |

Distinct used at most 50 records across ten boards. It evaluates six pairs on each of 15 requests. The comparison excludes computation, temperature transitions and monetary costs. The same boards gave 95.31%, 95.27% and 95.31% coverage on three [disjoint temperature grids](../../results/precision48/levels.csv). Swapping ranks 2 and 7 moved the unusual record outside the anchors and coverage fell to **69.23%**. This is a synthetic permutation. Use the method only with a justified cold-anchor protocol. Ten boards cannot validate early stopping at 24 or 36.

## Run the CLI

```sh
python3 src/precision48.py --view follow_xmc --chip XMC2016 --stop all
python3 src/precision48.py --view follow_cost --stop all --method staged
python3 src/precision48.py --view repeat --method staged --stop 48
python3 src/precision48.py --view exposure
python3 src/precision48.py --view follow_uno --method distinct
python3 src/precision48.py --method staged --total 143 --target-rmse 0.5 --stop 24 --schedule --addresses 1308000 --seed 42 --format csv
python3 src/precision48.py --method stable512 --total 143 --target-rmse 0.5 --scores examples/precision48_prefix.json
python3 src/precision48.py --method distinct --seed 42 --schedule
python3 src/precision48.py --method distinct --seed 42 --scores examples/precision48_distinct.json
```

Fix the seed and random board order before sampling. Prefix schedules index slots and positions from one and bit addresses from zero. Preserve all nine records on the reserved prefix even for a short schedule. For staged, use the actual stopping count. Input one object per prefix board with the full pair mean in percent and the mismatch count out of the scheduled draws. For UNO, use nine increasing temperatures and provide 15 rows of six full percentages in AB, Ai, Aj, Bi, Bj, ij order. Supply the same seed for planning and scoring. The [prefix](../../examples/precision48_prefix.json) and [temperature](../../examples/precision48_distinct.json) inputs are synthetic.

## Reproduction

Use the [project environment](../../README.md) and keep the hash-checked UNO archive outside the checkout. Each command replaces its own result tables. The first comparison uses seeds 20280511 and 20280521. The follow-up uses 20280611 and 20280621. Each seed gives 500,000 XMC and 300,000 UNO draws per frame. The separate XMC repeat uses 20280701 through 20280716, each with 500,000 allocations.

```sh
python3.12 -B src/precision48_study.py 2
python3.12 -B src/precision48_study.py 2 --follow
python3.12 -B src/precision48_repeat.py 3
curl -fL https://raw.githubusercontent.com/SEAL-IIT-KGP/The-SRAM-PUF-Calibration-Chronicles/b67b770c1f883f8cc6dce41206c859db0cc15307/Raw_data_UNO.zip -o ../uno.zip
python3.12 -B src/precision48_uno.py ../uno.zip
python3.12 -B src/precision48_uno.py ../uno.zip --follow
python3.12 -B -m unittest discover -s tests -p test_precision48.py
```
