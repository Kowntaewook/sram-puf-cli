# Sampling by chip number within each part

[Korean edition](../ko/block48.md) · [Protocol](validation/BLOCK48_PLAN.md) · [Previous comparison](quota48.md) · [Equations](../../METHODS.md) · [Tables](../../results/block48/)

**With the same 345 chips in their registered positions, mean RMSE across 240 original conditions fell 33.16%, from 0.127974 to 0.085540 pp.** This was 4.40% below the historical estimator lean48 at 0.089478 pp. When we randomized chip numbers within parts, all 176 paid-count conditions failed the coverage target. Use quota48 if the original numbering cannot be confirmed.

## Why RMSE previously rose 43.02%

The target averages the mismatch rate for all 36 pairs in a specified nine-record window on each of the 345 AuthentiMem RTNV boards, then averages across boards. Lean48 used 2,103 or 2,115 historical reads of these boards. Quota48 estimated stratum means from current observations alone.

- In the 108 conditions containing record 01, current values differed from the historical mean enough that removing the historical reference reduced RMSE in every case.
- In the other 132, the historical mean closely tracked the current truth. Removing it reduced average squared bias from 0.0000906 to 0.0000022 pp², but estimator variance rose from 0.0000148 to 0.0145843 pp². Which chips entered the sample became the dominant source of error.
- AMI3, CY3 and CY4 together accounted for 46.35–58.52% of the [projected variance](../../results/block48/diagnosis.csv) across eight prior allocations in development. These projections use the original sizes before pilot removal. Chips within a single part could differ substantially.

## Sampling change

Retain three uniform pilots and nine readings on each. Their sample standard deviation determines the nominal count of 24, 36 or 48. The larger of the reservation and the nominal count determines the bill. **The change affects how we select the remaining boards.** Split registered chip numbers within a part into at most three contiguous ranges, or divide one side of a cut by parity. Require at least two boards per initial subgroup. If pilots leave too few boards in a subgroup, transfer slots within that part. Weight each subgroup mean by its remaining size.

The calculator accepts no historical records, individual past scores or prior overall means. **Development used dispersion in windows 02–10, 11–19, 01–09 and 12–20 of the same panel.** The [boundaries, counts and radii](../../results/block48/plans.csv) retain information from these data. We [froze the rules](https://github.com/Kowntaewook/sram-puf-cli/commit/e125ca6) after seeing the development windows and previous summaries. These results concern repeated sampling on this inventory.

## Original 240 stop conditions

[Summary rows](../../results/block48/summary.csv) give every cell equal weight. Absolute bias is the magnitude of the mean signed error per cell. Errors and widths use percentage points. The established criterion averages cell RMSEs. Taking the square root after averaging cell MSEs instead gives a previous increase of 2.28%. Error scales differed substantially according to the presence of record 01.

| Method | Observed absolute bias | Mean RMSE | Root mean MSE | Width | Mean coverage |
|---|---:|---:|---:|---:|---:|
| lean48 | 0.015753 | 0.089478 | 0.127877 | 1.15283 | 99.99% |
| archived (quota48) | 0.001242 | 0.127974 | 0.130797 | 0.64500 | 98.73% |
| quota48 | 0.001212 | 0.127723 | 0.130509 | 0.64500 | 98.73% |
| cut | 0.000932 | 0.100025 | 0.102375 | 0.51333 | 98.95% |
| no_cy4 | 0.001002 | 0.101862 | 0.105202 | 0.54000 | 99.08% |
| **block48** | **0.000831** | **0.085540** | **0.088540** | **0.44167** | **98.98%** |

- Archived denotes the published quota48 result. The new quota48 run uses the same pilots with fresh residual samples. Cut permits only a 1–10 versus 11–15 split. Reoptimizing after forbidding only CY4 subdivision (no_cy4) raised RMSE to 0.101862 pp, showing how much the result depends on CY4.
- Against the published result, observed absolute bias fell 33.10% and width fell 31.52%. All 240 original cells had lower RMSE and 158 also had lower observed absolute bias. Mean positive excess above 95% rose from 3.727 to 3.975 pp.
- Against the paired quota48 run with shared random ranks, both metrics fell in 157 of 240 original cells. The repeat with different seeds gave 145. In the [variance check](../../results/block48/precision.csv), board-selection variance fell 53.14% and variance from short reads fell 67.70%. Mean predicted RMSE was 0.085602 pp. In each run all 240 original paired MSE changes had negative multiplicity-adjusted one-sided normal upper limits.
- **Both current-only methods have zero design bias.** The first run had a mean Monte Carlo standard error of 0.001024 pp and a maximum observed bias near 2.99 such standard errors. Finite simulation noise contributes to the observed reduction in absolute bias. It cannot establish a reduction in true bias.

As a benchmark, the previous even design with no fitted table had a mean RMSE of 0.189699 pp and a width of 1.57167 pp. The block48 result on known positions does not establish performance without development data.

## Which conditions benefited?

| Group | Cells | Lean48 RMSE | Published quota48 RMSE | Block48 RMSE |
|---|---:|---:|---:|---:|
| 24 | 80 | 0.098715 | 0.153825 | 0.109966 |
| 36 | 80 | 0.095710 | 0.125808 | 0.082659 |
| 48 | 80 | 0.074009 | 0.104290 | 0.063995 |
| with01 | 108 | 0.187945 | 0.139932 | 0.087180 |
| without01 | 132 | 0.008915 | 0.118190 | 0.084198 |
| natural | 80 | 0.074263 | 0.123531 | 0.082431 |
| other16 | 192 | 0.099012 | 0.128405 | 0.085779 |
| held | 24 | 0.115346 | 0.130097 | 0.088854 |
| extra | 24 | 0.132679 | 0.136327 | 0.092501 |

The 24, 36 and 48 rows refer to nominal decisions. With01 and without01 group the windows by inclusion of record 01. Other16 excludes the four development windows. Held and extra are the two earlier reserved and two additional combinations respectively. Natural covers ordinary assignments without additional conditional sampling. **Natural RMSE fell 33.27% from the previous study but remained 11.00% above lean48.** Lean48 also retained its advantage on the 132 conditions without record 01. These windows reuse the same boards. A new production lot still needs independent validation.

## Results by actual board count

The [paid-count table](../../results/block48/paid.csv) includes all 24 windows. Arrows read from the paired quota48 run to block48. The last two columns give the lowest block48 coverage in each run.

| Boards | Cells | Absolute bias | RMSE | Width | First run | Repeat |
|---|---:|---:|---:|---:|---:|---:|
| 24 | 48 | 0.001880 → 0.001554 | 0.176205 → 0.130675 | 0.860 → 0.660 | 97.40% | 97.12% |
| 30 | 24 | 0.001828 → 0.001051 | 0.142165 → 0.099752 | 0.700 → 0.520 | 98.07% | 98.38% |
| 36 | 96 | 0.001336 → 0.000904 | 0.126595 → 0.083861 | 0.635 → 0.425 | 96.83% | 96.95% |
| 48 | 96 | 0.000691 → 0.000474 | 0.105134 → 0.064818 | 0.545 → 0.335 | 97.51% | 97.59% |

All 288 nominal conditions and all 264 paid conditions reached at least 95% in both runs. The lowest simultaneous one-sided bounds by paid count were 96.13% and 96.25%. At 0.2 pp both early decisions use 36 boards, so we sampled their union separately. [Costs](../../results/block48/cost.csv) in the original windows matched the previous design at 41.24 boards and 294.72 records on average in the first run. The caps were 48 boards and 360 records. Counts reflect records consumed. We did not measure physical cycle time or purchase costs.

## Sensitivity to chip numbering

In the four development windows, we reassigned the 15 chips within each part using four random permutations. Each board kept all 36 pair rates together. In the [permutation analysis](../../results/block48/stress.csv), block48 passed 0 of 176 paid conditions and quota48 passed 176. Their minima were 71.19% and 97.15%. The gain depends heavily on the existing association between registered numbers and chip measurements. There is no evidence that numbering determines physical properties.

## Run the study

```sh
python3 src/block48.py --phase raw --group stops --repeat 0
python3 src/block48.py --phase raw --group natural --repeat 1
python3 src/block48.py --view paid --stop 36 --method block48 --repeat 0 --format csv
python3 src/block48.py --view stress --group paid --method block48 --format csv
python3 src/block48.py --view precision --scenario records_01_09 --group stops
python3 src/block48.py --view diagnosis --method quota48 --format csv
```

The live command assumes the known part inventory and defaults to quota48. Specify `--method block48` on all three commands only when the mapping from registered numbers to physical chips is confirmed. The calculator cannot authenticate this mapping. The field `board` uses one-based file order. Within each part it follows Chip1, Chip10–15, Chip2–9. The second row of the first part is Chip10.

```sh
python3 src/block48.py --method block48 --schedule --seed 41 --target-rmse .3
python3 src/block48.py --method block48 --schedule --seed 41 --target-rmse .3 --pilot 1.1 2.5 5.2
python3 src/block48.py --method block48 --input measurements.json --seed 41 --target-rmse .3
```

Replace the example pilot scores with actual measurements. Add `score_pct` to each row from the second command with the mean mismatch percentage over all pairs of the assigned nine or three positions. Save the full array as `measurements.json`. Fix the random seed and method in advance. Python 3.11+ with its standard library runs the live and report commands. Full replay requires the hash-matched input file, NumPy and h5py.

```sh
python3 src/block48_study.py --auth raw/authentimem/data.mat
```
