# Coverage for consecutive XMC starts and UNO records without temperature labels

[Reports](README.md) · [Korean edition](../ko/balance48.md) · [Locked plan](validation/BALANCE48_PLAN.md) · [All 21 prior misses](../../results/balance48/changes.csv)

**All 17 XMC and four UNO conditions that failed in the [previous study](transfer48.md) passed.** Ordinary allocations alone passed 68/72 XMC stopping checks. Using the planned conditional samples at six rare stops gave **72/72**. Drawing five of ten UNO boards at random before acquisition and reading nine records per board passed 14/14 conditions without temperature labels.

The target is the mean mismatch rate over all boards in the specified frame and all 36 pairs of nine records. A pass requires the two-sided 95% Wilson interval for simulated coverage to lie entirely within 94.5–95.5%. Invalid intervals count as misses. None occurred in the primary comparison. **Coverage by XMC stopping count ranged from 94.758% to 95.233%.** In 22 cells it fell below 95%. The criterion allows this and provides no lower guarantee of 95% per condition.

| Frame | Method | Overall | Early | By stop | Mean width (pp) | Audit RMSE (pp) |
|---|---|---:|---:|---:|---:|---:|
| XMC2016 | nearby | 12/12 | 12/12 | 31/36 | 1.255 | 0.319 |
| XMC2016 | balanced | 12/12 | 12/12 | **36/36** | **1.107** | **0.281** |
| XMC2015 | nearby | 12/12 | 12/12 | 26/36 | 1.300 | 0.333 |
| XMC2015 | balanced | 12/12 | 12/12 | **36/36** | **1.167** | **0.297** |
| UNO | blind | 10/14 | — | — | 1.752 | 0.472 |
| UNO | complete | **14/14** | — | — | **1.528** | **0.395** |

[Means](../../results/balance48/summary.csv) give equal weight to overall cells within a frame. The original XMC point policy and stopping rule stay fixed. RMSE measures the error of the interval center. Each seed separately passed all 120 XMC and 14 UNO checks for the new methods. Both years, windows and temperature grids informed development before replay with fresh allocations. Boards overlap and several scenarios permute the same records. Transfer to new devices remains untested.

## What went wrong on XMC

1. **Eleven misses at 48 boards.** These paths continued after large standard errors at both earlier looks. In the new replay, the previous rule had a mean bias of +0.102 pp across these cells. On average, 4.512% of intervals were wholly above the reference and 1.174% wholly below. At 0.5 pp in 2015 starts 29–37, bias moved from +0.146 to −0.048 pp and coverage from 93.179% to 95.004%.
2. **Six misses at 36 boards.** Three showed undercoverage and three overcoverage. Moving the center alone with the old width produced 96.689–98.143% coverage across all 72 exact stops. Reducing width accounted for the lower estimation error. At 24 boards both rules passed all 24 cells.
3. **Low precision in rare paths.** Four previous 0.5 pp / 48 cells had only 845–1,203 draws. No possible hit count could meet the Wilson criterion. The [ordinary replay](../../results/balance48/ordinary.csv) still had just 2,730–3,600 draws for those four cells. The previous method failed all four again on the [larger conditional samples](../../results/balance48/rare.csv). Sample size explains only part of the failure.

In the [paired comparison](../../results/balance48/xmc.csv) the previous method passed 57/72. It recovered three historical misses and newly failed 2015 starts 29–37 at 0.5 pp / 36 boards. Coverage in this cell improved from 94.534% to 94.901% with the new method. Comparing only against the historical 55/72 would overstate the effect.

## Calculation and acquisition costs

The [rule](../../src/balance48_method.py) reserves nine records for the first $n$ boards. Targets $t$ of 0.5, 0.4, 0.3 and 0.2 pp reserve 24, 24, 30 and 36 boards respectively. Let $y_i$ be the 36-pair mean percentage for board $i$, $F$ the mean of these rates, $M$ their median and $B$ the mismatch percentage over 160 independent pair and address draws with replacement per board. Set $I=1$ at a 24-board stop and zero otherwise. Report $C\pm W$.

$$
A=M+0.09-0.10(M-3.6)-0.07(t-0.35)+0.015I
$$

$$
V=\max(0,0.069^2\cdot24/n+0.0035(M-3.6)+0.0006I)
$$

$$
C=A+B-F,\qquad W=1.959964\sqrt{V+\frac{\sum_i y_i(100-y_i)}{160 n^2}}.
$$

The median reduces the influence of unusually large scores. The centered random term $B-F$ has conditional mean zero given the recorded data. Removing it and its variance yielded a deterministic `anchor` with audit RMSE of 0.062 pp but only 15 passes in 120 checks. The `balanced` interval retains the original randomized comparisons for calibration. These draws add no new sensor information. Over the 24 overall cells mean width fell from 1.277 to 1.137 pp and audit RMSE from 0.326 to 0.289 pp. **Absolute bias rose in 20 cells and increased on average from 0.017 to 0.031 pp.** All 24 cells at 48 boards showed lower absolute bias.

[Cost estimates](../../results/balance48/budget.csv) include all reserved prefix records even after an earlier stop. The two rules used identical requests and had identical costs in [every batch](../../results/balance48/cost.csv), with at most 48 boards. Relative to fixed46 on XMC2016, mean additional cost fell **86.32%** from ₩632,510 to ₩86,519 and total cost fell **28.64%** from ₩1,906,077 to ₩1,360,086. These savings come from the existing acquisition plan. Estimates apply [base prices](../../cost_inputs.json) to the actual last boot requested on each board. The spaced-record study used different boot indices. For XMC2015, prices were unavailable and mean total boot cycles fell from 3,236.5 to 2,255.0.

## UNO without temperature labels

The earlier design used 47 records on ten boards and compared flagged pairs with the same pair of positions on other boards. A single exceptional record was observed with probability 47/90. With no flag the interval allowed for a contribution of 0–0.84 pp. Moving records on just one board alters pair differences relative to other boards. [When the exceptional record was missed](../../results/balance48/flags.csv), the upper bound fell short in 5.93–6.43% of draws at positions 3, 4 and 5, versus 3.76% at position 9. A uniform increase in the upper bound would worsen overcoverage at position 9.

| Swap | Prior, flag | Prior, clear | Prior overall | New overall |
|---|---:|---:|---:|---:|
| OneBoard3 | 94.829% | 94.070% | 94.467% | 95.258% |
| OneBoard4 | 94.932% | 93.569% | 94.282% | 95.258% |
| OneBoard5 | 95.068% | 93.716% | 94.423% | 95.258% |
| OneBoard9 | 95.528% | 96.239% | 95.868% | 95.258% |

Draw five of ten boards uniformly without replacement and compute all 36 pairs per board. Reordering any board's nine records preserves both the mean and maximum. Flag a board if any pair exceeds 30%. The rule assumes at most one exceptional board. Let $m$ and $s$ be the mean and sample standard deviation of the mean scores of the $n$ unflagged boards. Set $u=(n+5)s\sqrt{1/n-1/(n+5)}/10$ and $q=\sqrt{0.6u^2+0.4(0.03m)^2}$.

- For a flagged board with mean $x$, use center $0.9m+0.1x$ and half-width $2.33q$.
- With no flag use lower endpoint $m-1.85q$ and upper endpoint $m+1.85q+0.75$ to allow for an unobserved exceptional board.

[Simulations](../../results/balance48/uno.csv) showed lower width and audit RMSE in all 14 cells. Bias in the original grid moved from −0.172 to −0.190 pp. The number of boards read fell from ten to five and records from 47 to 45, while full pair calculations rose from 88 to 180. Costs exclude temperature changes and computation. **Select one plan before acquisition. Do not append this plan to a partial blind run.**

[Exact enumeration](../../results/balance48/exact.csv) gave 240/252 or **95.238%** in every condition. On the original grid 120/126 sets covered in each group with and without the exceptional board. The original and ten permutations share identical outcomes. In an exploratory [rounding check](../../results/balance48/rounding.csv) with the reference held fixed, rounding inputs to one decimal place moved Grid3 to 241/252 or 95.635%, above the tolerance. Preserve input precision.

## Reproduction

Seeds 20281111 and 20281121 each contribute 1.2 million XMC allocations per year and window, and 400,000 per UNO frame. Costs use the first 1,250 allocations in each of 12 batches per year, window and target. Separate seeds 20281131 and 20281141 use distinct streams by year. Each retains the first 90,000 draws per window continuing at both 24 and 36 boards at 0.5 pp. [Proposal counts](../../results/balance48/proposals.csv) share paths across windows within year and seed. Conditional draws apply only to the six specified stop checks. Overall, early and cost results exclude them.

The CLI uses the standard library. The [XMC example](../../examples/balance48_prefix.json) supplies the full 36-pair mean percentage and mismatch count out of 160 for each reserved board in order. The [UNO example](../../examples/balance48_complete.json) supplies five rows in schedule order with 36 pair percentages each. Both examples are synthetic.

```sh
python3 src/balance48.py
python3 src/balance48.py --view changes
python3 src/balance48.py --view ordinary --method balanced --target-rmse 0.5 --stop 48
python3 src/balance48.py --view rare --method balanced
python3 src/balance48.py --view xmc --chip XMC2015_block_04 --target-rmse 0.5 --stop 48 --format json
python3 src/balance48.py --view budget --chip XMC2016_block_08
python3 src/balance48.py --view flags --chip OneBoard4
python3 src/balance48.py --view exact --chip OneBoard9
python3 src/balance48.py --view rounding --chip Grid3
python3 src/balance48.py --method balanced --total 144 --target-rmse 0.5 --seed 42 --addresses 1308000 --schedule --format csv
python3 src/balance48.py --method balanced --total 144 --target-rmse 0.5 --stop 48 --input examples/balance48_prefix.json
python3 src/balance48.py --method complete --seed 42 --schedule
python3 src/balance48.py --method complete --input examples/balance48_complete.json
```

Full regeneration requires the [research environment](../../README.md), a C++17 compiler and the UNO archive outside the repository. Each command overwrites its corresponding result tables.

```sh
python3.12 -B src/balance48_study.py --workers 4
python3.12 -B src/balance48_rare.py --workers 4
curl -fL https://raw.githubusercontent.com/SEAL-IIT-KGP/The-SRAM-PUF-Calibration-Chronicles/b67b770c1f883f8cc6dce41206c859db0cc15307/Raw_data_UNO.zip -o ../uno.zip
python3.12 -B src/balance48_uno.py ../uno.zip --workers 4
python3.12 -BS src/balance48_report.py
python3.12 -B -m unittest discover -s tests -p test_balance48.py
```
