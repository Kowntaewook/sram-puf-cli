# How much historical data does a repeat measurement need?

[Korean edition](../ko/lean48.md) · [Plan](validation/LEAN48_PLAN.md) · [Previous study](native48.md) · [Equations and inputs](../../METHODS.md) · [Tables](../../results/lean48/)

**Using about 32% fewer archived reads on the same 345 boards, the new rule reduced mean absolute bias by 23.13% and mean RMSE by 10.81% across 240 original-scale stop conditions.** The design requires matching the current boards to their individual histories. The 48-board limit applies to the current run.

## Why absolute bias increased in 46 cells

We fixed the 46 original cells in which native48 had higher absolute bias than band48 in the [previous comparison](../../results/native48/changes.csv). There were 7, 10 and 29 at stops 24, 36 and 48. Thirteen increases had support after multiplicity adjustment. All 46 omitted record 01.

In the [signed bias decomposition](../../results/lean48/diagnosis.csv), the historical mean minus the current truth had the same sign as native48 bias in all 46 cases. Carrying forward that historical mean alone produced greater absolute bias than band48 in 44. The mean absolute historical gap was 0.010809 pp. After the current sample update, mean absolute bias was still 0.010694 pp. Weighting the prominent record changed signed bias by only 0.000004 pp on average in magnitude. The 15 conditions omitting record 17 or 19 contributed 58.70% of the summed increase in absolute bias. This accounting describes estimator behavior. The physical mechanism remains unknown.

## Changes to the estimate

1. Read positions 1, 5 and 9 in each nine-record reference window. If all three pair rates are below 3%, keep those three records. Otherwise use all nine on that board.
2. Separate a prominent shared record, then subtract each reserved board's historical score from its current core score. Limit individual differences to ±0.1 pp. Add one quarter of their mean to the historical panel mean.
3. Restore the prominent record's contribution using the representation of historically high scores in the reservation. Center every interval on the new estimate and retain its previous width. In the [width check](../../results/lean48/width.csv), `peak_count` counts detections.

## Results on the same assignments

We scored new assignments after the [freeze](https://github.com/Kowntaewook/sram-puf-cli/commit/01f9b92). The [averages](../../results/lean48/summary.csv) run from **native48 to lean48**, evaluated on identical draws. Each condition contributes equally to the mean magnitude of signed bias and to mean RMSE. Errors and widths are in percentage points.

| Group | Cells | Absolute bias | RMSE | Both lower | Width retained | Minimum coverage |
|---|---:|---:|---:|---:|---:|---:|
| 24 | 80 | 0.023317 → 0.017338 | 0.107037 → 0.099025 | 52 | 1.23250 | 100% |
| 36 | 80 | 0.026178 → 0.019741 | 0.105303 → 0.096050 | 53 | 1.17500 | 100% |
| 48 | 80 | 0.012736 → 0.010759 | 0.089429 → 0.074073 | 49 | 1.05100 | 99.80% |
| All stops | 240 | 0.020744 → 0.015946 | 0.100590 → 0.089716 | 154 | 1.15283 | 99.80% |
| Earlier losses | 46 | 0.010773 → 0.010060 | 0.023987 → 0.010983 | 31 | 1.10048 | 100% |
| Other stops | 194 | 0.023108 → 0.017342 | 0.118753 → 0.108385 | 123 | 1.16525 | 99.80% |
| Natural | 80 | 0.012573 → 0.010890 | 0.089302 → 0.074331 | 46 | 1.06588 | 99.81% |

Each of 20 original windows used 20,000 ordinary assignments shared across targets of 0.2, 0.3, 0.4 and 0.5 pp. Natural results include all assignments. At least 4,968 reached 48 per cell. For stops 24 and 36 we drew [3,000 conditional assignments per cell](../../results/lean48/cells.csv) separately. Only ordinary draws determine stop frequency and cost.

- [Individual comparisons](../../results/lean48/changes.csv) showed lower RMSE in all 46 earlier losses. Absolute bias fell in 31 and rose in 15. Mean reductions were 54.21% for RMSE and 6.62% for absolute bias. The earlier comparator band48 achieved still lower mean absolute bias of 0.006583 pp on these cells. Only nine beat band48 on both metrics.
- RMSE fell in 239 of 240 stop conditions. Absolute bias rose in 86. [Multiplicity-adjusted paired comparisons](../../results/lean48/paired.csv) supported 101 joint gains and 57 absolute bias increases. Corresponding counts among the earlier 46 were 30 and 14.
- Both errors increased only for 01–09 at target 0.3 pp and stop 24. The RMSE change was +0.000051 pp. We selected that case after scoring for a [separate 30,000-draw follow-up](../../results/lean48/follow.csv). RMSE went from 0.214342 to 0.213189 pp, reversing direction with inconclusive evidence. Absolute bias rose again, from 0.003636 to 0.024247 pp.
- Observed coverage exceeded 95% at every stop. The minimum simultaneous one-sided Wilson lower bound across the 240 original conditions was 99.59%. Recentring with the same widths left considerable overcoverage at 99.99% on average.

## Archive and measurement costs

[Historical reads](../../results/lean48/history.csv) fell from 3,105 to 2,103 for 02–10 and 2,115 for 11–19. The screen kept three records on 167 and 165 boards respectively, saving 32.27% and 31.88%. Replay loads the entire file to score the estimators and verify the source. Savings count records consumed by the new rule. We did not measure prospective acquisition costs or disk latency.

[Current runs](../../results/lean48/cost.csv) retained the previous average of 46.18 boards and 309.54 reads, with maxima of 48 and 360. This saves 1.73% against always reaching 48 under the same reservation schedule averaging 315 reads. A stop at 24 still reserves 36 boards at the 0.2 pp target.

[Point controls](../../results/lean48/sensitivity.csv) using all nine records in the new formula gave 0.015885 pp absolute bias and 0.089735 pp RMSE by stop, close to the screened rule. Always using three records gave 0.082781 and 0.143512 pp. Screening the first three gave 0.078655 and 0.151078 pp. Screening positions 2, 5 and 8 gave 0.017095 and 0.090071 pp. Omitting the matched core update gave even lower values of 0.009935 and 0.010230 pp in the earlier 46. The core update alone cannot explain the gains.

## Limits on other record combinations

We separately checked two previously held combinations and two new ones. The latter combine either record 01 or 02 with 04–10 and 20, using 11–19 as reference. Both metrics fell on average in each set of 24 stops. Both rose in five previously held and nine new conditions. Minimum coverage was 99.88% and 99.67% respectively. All nine new joint losses started with record 02. Mean signed bias on that combination went from −0.05485 to −0.06218 pp.

Development used earlier summaries and pilot assignments. These windows share devices and records. Transfer to a new batch remains untested. Physical board identity and disjoint source and target records must be established outside the calculator.

## Reproduction

```sh
python3 src/lean48.py --phase raw --group loss46
python3 src/lean48.py --phase raw --method lean48
python3 src/lean48.py --view diagnosis --scenario drop_19
python3 src/lean48.py --view changes --phase raw --group loss46 --reference native48
python3 src/lean48.py --view history
python3 src/lean48.py --view sensitivity --phase raw --group stops
python3 src/lean48.py --view follow
```

Reports use the Python 3.11+ standard library. Full replay requires NumPy, h5py and the hash-matched AuthentiMem source. Omit `--fast` without a C++17 compiler.

```sh
python3 src/lean48_study.py --auth raw/authentimem/data.mat --fast
```
