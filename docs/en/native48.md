# Estimation on the original measurement scale

[Korean edition](../ko/native48.md) · [Frozen plan](validation/NATIVE48_PLAN.md) · [Previous study](band48.md) · [Equations](../../METHODS.md) · [Tables](../../results/native48/)

**Across 20 unscaled windows, mean absolute bias at natural stopping fell 94.53% and mean RMSE fell 73.35%.** Coverage exceeded 95% in all 240 stop conditions. Both errors fell in 194 of them. In the remaining 46, only RMSE fell. This comparison assumes a separate reference window on the same 345 boards.

## Results on original records

We used the 345 AuthentiMem RTNV boards and omitted one record at a time from 01–10 and 11–20. For each of these 20 windows we averaged bit mismatch over all 36 pairs of the nine retained records on each board and then over the entire panel. [Standard deviations](../../results/native48/sensitivity.csv) retained their original values of 2.788–3.572 pp. The legacy names `auth_0.50` and `auth_0.50_later` denote 02–10 and 11–19. Use `phase` to distinguish original and rescaled scores.

[Cell means](../../results/native48/summary.csv) run from band48 to native48. Each combination of a window and a 0.2, 0.3, 0.4 or 0.5 pp target gets equal weight. Absolute bias is the magnitude of each cell's mean signed error, averaged across cells. Errors and widths are in percentage points. The last column gives the minimum one-sided simultaneous 95% Wilson lower bound for native48.

| Stop | Cells | Absolute bias | RMSE | Both lower | Width retained | Minimum coverage | Lower bound |
|---|---:|---:|---:|---:|---:|---:|---:|
| 24 | 80 | 0.27864 → 0.02300 | 0.41339 → 0.10673 | 73 | 1.23250 | 39.67% → 98.50% | 97.49% |
| 36 | 80 | 0.27090 → 0.02576 | 0.39685 → 0.10552 | 70 | 1.17500 | 30.13% → 98.40% | 97.37% |
| 48 | 80 | 0.23020 → 0.01280 | 0.32990 → 0.08978 | 51 | 1.05100 | 54.20% → 98.13% | 97.76% |
| All stops | 240 | 0.25991 → 0.02052 | 0.38005 → 0.10067 | 194 | 1.15283 | 30.13% → 98.13% | 97.37% |
| Natural | 80 | 0.23144 → 0.01266 | 0.33630 → 0.08962 | 52 | 1.06586 | 53.77% → 98.13% | 97.79% |

Each window contributed 20,000 ordinary assignments reused across four targets. Natural results use all of them. Each 48-board stop had at least 4,893 ordinary observations. At 24 and 36 boards we sampled 3,000 assignments separately per cell conditional on ending at that stop. In the [raw table](../../results/native48/raw.csv) filter on `primary=1`. Other rows retain early stops seen in the ordinary replay. Only ordinary assignments determine frequency and cost.

The [paired comparisons](../../results/native48/paired.csv) supported every RMSE reduction after adjusting for 320 comparisons. They supported both improvements in 137 stop cells and 39 natural cells. Absolute bias increases had support in 13 and 8 respectively. The stop average of 99.46% coverage remains conservative. These estimates concern resampling a fixed panel. Future devices may behave differently.

## What drove the gains and remaining bias

No original board fell 0.25–0.50 pp above the panel minimum pair value used by the earlier simulation. All original assignments took the existing balanced route. We used an all-board mean from a separate nine-record history, with a small update from observed scores between 1.5 and 3 pp. If at least one third of reserved boards nominate a common prominent record and it wins outright, we separate it, estimate its contribution to the original mean, add that contribution back and recenter the interval. Any record can win.

An [exploratory split](../../results/native48/slices.csv) isolates the 36 natural cells containing record 01. Mean absolute bias fell from 0.50652 to 0.01871 pp. Intervals moved on 719,292 of 720,000 assignments there. Without 01, only 756 of 880,000 intervals moved. In those 44 cells mean absolute bias rose from 0.00637 to 0.00770 pp. RMSE fell from 0.17010 to 0.02458 pp, but simply carrying forward the historical mean yielded 0.00831 pp. With record 01, carry-forward RMSE was 0.53918 pp.

[Removing moment weighting](../../results/native48/ablation.csv) gave 0.07811 pp absolute bias and 0.12506 pp RMSE across stops. Weighting reduced these to 0.02052 and 0.10067 pp. At natural stopping the unweighted estimate had lower absolute bias at 0.01135 pp and higher RMSE at 0.09709 pp. These controls measure point accuracy only.

## The six earlier regressions

[Replaying the original selections](../../results/native48/diagnosis.csv) traced all six to simulations with SD 0.50 pp, each omitting one record from 11–20. The score band always contained 90 boards and none lay within 0.01 pp of its edges. The fixed ratio from 02–10 was 1.551504. Ratios on the evaluation windows ranged from 1.541823 to 1.556087. Ratio error had the same sign as bias in all six. The remainder also mattered for omissions 14 and 15. This is an accounting identity. Only three earlier increases had statistical support within the selected six.

Ratio error below comes from the archived simulation. The final three columns are [paired results on new draws](../../results/native48/stress.csv) at target 0.2 pp. In simulations only, we mixed a small share of the earlier rank estimator into the band mean route.

| Omitted | Stop | Ratio error | Simulated absolute bias | Original absolute bias | Original RMSE |
|---|---:|---:|---:|---:|---:|
| 13 | 24 | −0.001911 | 0.001367 → 0.001209 | 0.004679 → 0.002630 | 0.18955 → 0.01478 |
| 14 | 24 | +0.000482 | 0.000998 → 0.000937 | 0.009254 → 0.006009 | 0.18852 → 0.01604 |
| 19 | 24 | +0.004083 | 0.004520 → 0.004437 | 0.015149 → 0.023337 | 0.18687 → 0.02794 |
| 13 | 36 | −0.001911 | 0.001596 → 0.001593 | 0.039038 → 0.003347 | 0.23628 → 0.01453 |
| 15 | 36 | +0.000327 | 0.000575 → 0.000485 | 0.034886 → 0.005638 | 0.23293 → 0.01625 |
| 19 | 36 | +0.004083 | 0.004146 → 0.003954 | 0.000472 → 0.023745 | 0.22696 → 0.02809 |

Both errors fell in the six simulated cases. Four joint gains had statistical support. On original scores, omitting record 19 left the historical mean of 3.69382% above the target of 3.67155% by 0.02227 pp. The small update could not absorb that gap. The previous bias at 36 boards was close to zero.

Across [all 40 simulated stops](../../results/native48/compressed.csv), mean absolute bias rose slightly from 0.004677 to 0.004688 pp while RMSE fell from 0.022273 to 0.022155 pp. Both rose in seven cases. Minimum coverage was 97.51%. For [55 earlier conditions](../../results/native48/archive.csv) we recomputed affected paths and reused unaffected results. The two allocations had minimum coverage of 96.01% and 95.825%.

## Additional combinations and cost

Development used summaries of all 20 windows and pilots on three windows. After the [freeze](https://github.com/Kowntaewook/sram-puf-cli/commit/a60a463), we scored 01 with 11–18 and 02–09 with 20. Their sources were 02–10 and 11–19 respectively. Across 24 stop cells, minimum coverage was 98.56% with a simultaneous lower bound of 98.30%. Mean absolute bias fell from 0.30089 to 0.03951 pp and RMSE from 0.40349 to 0.11907 pp. Both fell in 19 cells. The two combinations reused boards and records. Independent production lots remain untested.

[Ordinary assignments](../../results/native48/cost.csv) used 46.18 boards and 309.54 reads on average, with maxima of 48 and 360. This saves 1.73% against always reaching 48 with the same reservation schedule, averaging 315 reads. The previous design incurred identical charges. [Width](../../results/native48/width.csv) stayed the same to rounding precision. A 24-board stop at target 0.2 pp still pays for 36 boards.

**These are incremental costs given 3,105 existing reference reads on the same 345 boards per source.** Building both sources takes 6,210 reads. The calculator cannot authenticate panel membership. A matching count alone is insufficient to transfer the rule.

## Reproduction

```sh
python3 src/native48.py --phase raw --group natural
python3 src/native48.py --phase raw --group 36
python3 src/native48.py --view stress
python3 src/native48.py --view slices --group natural
python3 src/native48.py --phase held
python3 src/native48.py --view changes --phase raw --scenario drop_19
```

Reports and live calculations use the Python 3.11+ standard library. Full replay needs NumPy, h5py and the hash-matched archive. Omit `--fast` without a C++17 compiler.

```sh
python3 src/native48_fit.py --auth raw/authentimem/data.mat
python3 src/native48_study.py --auth raw/authentimem/data.mat --fast
```
