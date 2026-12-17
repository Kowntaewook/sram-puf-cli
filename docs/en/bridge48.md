# XMC estimates for unseen boot windows

[Reports](README.md) · [Korean edition](../ko/bridge48.md) · [Frozen plan](validation/BRIDGE48_PLAN.md) · [Summary](../../results/bridge48/summary.csv) · [Individual cells](../../results/bridge48/diagnosis.csv)

**Both fits excluded the same boot window in both years.** Relative to the previous fit, mean absolute bias fell by 25.98% and mean RMSE by 24.50% on XMC2015. The reductions were 39.38% and 22.00% on the earlier 22 cells. Both metrics improved in every one of those 22 cells on each seed. The minimum observed coverage across 176 cells was 99.274%. Width and measurement cost stayed fixed.

## Why absolute bias rose in the previous study

The [previous study](narrow48.md) compared stable_window with narrow_window. The [historical decomposition](../../results/bridge48/historical.csv) shows higher absolute bias in 56 of 88 XMC2015 cells. Mean absolute bias rose from 0.03424 to 0.03986 pp (**16.43%**). In the [22 cells where joint previously had higher absolute bias than adjusted](../../results/stable48/diagnosis.csv), 17 regressed and the mean rose from 0.03685 to 0.04359 pp (**18.28%**). All 13 shared cells regressed. These figures use the original allocations. The comparison below replays both methods on the same fresh draws.

- **The median needed different corrections across windows.** Averaging the four unconditional targets in XMC2015 window 04, the population mean exceeded the expected sample median by 0.13025 pp. The model added only 0.06792 pp. In 08 the gap was 0.05613 pp and the model added 0.11189 pp. A common shift would worsen one of these two errors. Each window contributes 20 cells including overall, early and exact stops.
- **Two windows accounted for much of the underestimation in the earlier 22.** XMC2015 window 10 needed 0.09676 pp and received 0.06439 pp. XMC2016 window 02 needed 0.09832 pp and received 0.03370 pp. All eight cells regressed. Four cells from XMC2016 window 07 and one early-stop cell from window 11 improved.
- **Lower RMSE can coexist with higher mean absolute bias.** For XMC2015 the mean error variance fell by 0.007319 pp² while mean squared bias rose by 0.000397 pp². For the 22, variance and squared bias fell by 0.007416 and 0.000212 pp². Squaring gives more weight to improvements in cells with large errors.

## Separating the changes by refitting

The [development comparison](../../results/bridge48/ablation.csv) replays matched window exclusions on 72 exact stops and 56 additional cells. The XMC2016 window 11 early-stop aggregate at 0.3 pp is outside this set of 128, leaving 21 of the earlier 22. Each entry gives mean absolute bias / mean RMSE in pp.

| Model | XMC2015, 64 | Earlier 21 | All 128 |
|---|---:|---:|---:|
| stable | 0.03653 / 0.13498 | 0.03750 / 0.13510 | 0.03811 / 0.14226 |
| loss45 | 0.04541 / 0.14090 | 0.06393 / 0.14767 | 0.04680 / 0.15049 |
| shape45 | 0.03780 / 0.10461 | 0.04556 / 0.10374 | 0.02989 / 0.10087 |
| narrow | 0.03777 / 0.10458 | 0.04535 / 0.10364 | 0.02986 / 0.10084 |
| blend | 0.03222 / 0.08478 | 0.03420 / 0.08705 | 0.02802 / 0.08312 |
| penalty | 0.03793 / 0.10586 | 0.04608 / 0.10534 | 0.02971 / 0.10180 |
| equal | 0.03770 / 0.10445 | 0.04585 / 0.10409 | 0.02951 / 0.10065 |
| residuals | 0.03135 / 0.09758 | 0.03685 / 0.09831 | 0.02850 / 0.09710 |
| fallback | 0.02761 / 0.08716 | 0.02195 / 0.08561 | 0.02602 / 0.08598 |
| bridge | 0.02837 / 0.07978 | 0.02778 / 0.08096 | 0.02370 / 0.07875 |

1. Switching only the loss from stable to the preceding settings (loss45) shifted signed bias from −0.00306 to −0.04953 pp in XMC2015 window 10 and from −0.03811 to −0.09956 pp in XMC2016 window 02. Adding moments and tail frequencies (shape45) partly recovered these losses. In that step XMC2015 window 04 changed from +0.05049 to −0.05056 pp while window 08 changed from +0.01064 to +0.05637 pp. Raising the conditional training count from 45,000 to 180,000 in narrow changed little.
2. The blend control averages the preceding fitted and year-exclusion rules. Starting from narrow, we changed the penalties (penalty), weighted the cells equally (equal), then added residual quantiles (residuals). Residuals improved both target groups more than the weight and penalty changes alone.
3. The new fixed formula alone (fallback) had the smallest absolute bias in both target groups. Averaging it with the new fit (bridge) produced the lowest RMSE in all three columns and the lowest mean absolute bias over 128 cells. This comparison uses development data.

## Rule and training support

Each reserved board supplies 36 pair scores from nine consecutive starts. Let f be the board mean of the pair scores xᵢⱼ. Estimate the common effect of start i as aᵢ = Σⱼ≠ᵢ(xᵢⱼ − f) / 7. The residuals xᵢⱼ − f − aᵢ − aⱼ sum to zero over the pairs sharing each start. We [add five features](../../src/bridge48_method.py) by linearly interpolating the 10th, 25th, 50th, 75th and 90th percentiles within a board, then averaging each percentile over boards.

The [fit](../../src/bridge48_fit.py) minimizes the equal-cell mean of squared biases plus 0.00075 times mean within-cell MSE and 0.00000025 times the sum of squared coefficients weighted by feature second moments. Coefficient 13 of 77 stays at zero. Both years use the same [fixed rule](../../src/bridge48_method.py).

`M + 0.14 + 0.22 × clip(F − M − 0.09 − 0.7R, −0.4, 0.4) − 0.10S`

M and F are the median and mean of board pair averages. R is the [existing weighted average](../../src/moment48_method.py) of the assigned triple score minus the board pair mean. S averages the board-level third moments of centered pair scores divided before cubing by the standard deviation of 84 triple scores plus 0.03.

Set the live CLI argument `--scope` from training support before observing scores. Use `known` for the full fit, `new-year` for the common fixed formula, or `new-window` to average these two for a previously unseen window in a known year. The holdout study uses [refits](../../src/bridge48.json) excluding the matching window in both years. Supplying a previously trained window to the live CLI with `new-window` cannot reproduce an omitted-window refit.

## Window exclusions on fresh allocations

We measure the error of the **verification interval center** against the mean bit disagreement rate across all boards and 36 pairs for each year and window. The original point estimate and stopping rule remain unchanged. We compute the absolute value of the signed mean error and the RMSE within each cell, then weight cells equally. Entries compare narrow_window → bridge_window in pp. Groups overlap. The union of the primary groups contains 97 cells, leaving 79 outside it.

| Group | Mean absolute bias | Mean RMSE | Bias improved | RMSE improved | Both improved |
|---|---:|---:|---:|---:|---:|
| XMC2015 | 0.03986 → 0.02950 | 0.10529 → 0.07950 | 64 | 86 | 64 / 88 |
| prior22 | 0.04359 → 0.02642 | 0.10281 → 0.08019 | 22 | 22 | 22 / 22 |
| overlap13 | 0.03006 → 0.01631 | 0.10086 → 0.07816 | 13 | 13 | 13 / 13 |
| union97 | 0.04201 → 0.03057 | 0.10532 → 0.07983 | 73 | 95 | 73 / 97 |
| other79 | 0.01248 → 0.01172 | 0.09263 → 0.07532 | 45 | 79 | 45 / 79 |
| XMC2016 | 0.01766 → 0.01472 | 0.09396 → 0.07611 | 54 | 88 | 54 / 88 |
| prior14 | 0.01564 → 0.01237 | 0.10269 → 0.07500 | 8 | 14 | 8 / 14 |
| stops | 0.02639 → 0.01984 | 0.09852 → 0.07498 | 48 | 72 | 48 / 72 |
| total | 0.02876 → 0.02211 | 0.09962 → 0.07780 | 118 | 174 | 118 / 176 |

- The two averages fell by 23.12% and 21.90% overall. Each seed showed 118 joint improvements, 58 increases in absolute bias and two increases in RMSE. Applying a Bonferroni normal approximation to the 352 signed mean errors across both methods gives 115 decreases and 58 increases in pooled absolute bias, with three directions uncertain. All 22 reductions in the earlier group survive this check. In those cells the paired Monte Carlo standard errors were at most 0.000038 pp for the signed bias difference and 0.000011 pp² for the MSE difference.
- **Both errors increased in XMC2015 window 02 at targets 0.3 and 0.2 pp.** Its unconditional gap averaged just 0.00347 pp. At 0.2 pp on development draws, both the new fit and the fixed rule overestimated the mean, with biases of +0.04821 and +0.07530 pp. On fresh draws the mixture raised absolute bias from 0.02571 to 0.06164 pp and RMSE from 0.07988 to 0.08656 pp. We retained the frozen rule for these cases.

## Training support and coverage

| All 176 cells | Mean absolute bias | Mean RMSE | Both improved | Both worse |
|---|---:|---:|---:|---:|
| narrow → bridge | 0.00103 → 0.00085 | 0.09559 → 0.09260 | 97 | 4 |
| narrow_year → bridge_year | 0.02918 → 0.02481 | 0.09161 → 0.08545 | 121 | 14 |
| narrow_window → bridge_window | 0.02876 → 0.02211 | 0.09962 → 0.07780 | 118 | 2 |

Under year exclusion, mean absolute bias on the earlier 14 rose by 44.59% from 0.01296 to 0.01874 pp. Both errors increased in four of them. Mean RMSE fell from 0.08393 to 0.08131 pp. These [14 earlier regressions on stable](../../results/narrow48/diagnosis.csv) have a different selection criterion from the earlier 22.

Each column gives the minimum over 176 cells. We report observed coverage for the matched predecessor and the new method, plus pooled two-sided 95% Wilson lower limits and one-sided 95% Bonferroni Wilson lower limits across the 176 cells per method.

| Method | Previous pooled | First seed | Second seed | Pooled | Per cell | Simultaneous |
|---|---:|---:|---:|---:|---:|---:|
| bridge | 97.549% | 96.8995% | 96.9065% | 96.903% | 96.881% | 96.864% |
| bridge_year | 97.561% | 98.999% | 99.022% | 99.011% | 98.998% | 98.988% |
| bridge_window | 95.754% | 99.260% | 99.287% | 99.274% | 99.263% | 99.254% |

All 176 cells reached at least 95% observed coverage in each of the three scopes. XMC2016 window 10 had the lowest window-exclusion coverage at 0.4 pp and the lowest full-fit coverage at 0.5 pp. The full-fit minimum declined. Coverage was conservative, with all three methods above the original 94.5–95.5% band in every cell (0/176 inside). Both panels and split outcomes informed the design and fixed constants. New assignments test sensitivity within these panels. Coverage on independent hardware remains unverified.

## Width and measurement cost

Mean width stayed at 0.56518 pp, preserving the 45% reduction from stable. Targets 0.5, 0.4, 0.3 and 0.2 pp reserve 24, 24, 30 and 36 boards respectively. The union of recorded starts, 160 bit draws per reserved board and maximum of 48 boards were unchanged. The [cost model](../../results/bridge48/budget.csv) gave identical costs for both methods. Compared with fixed46, XMC2016 incremental cost fell from KRW 632,374 to KRW 86,177 (86.37%) and total cost fell by 28.66%. XMC2015 incremental cycles fell from 1,182.03 to 195.73 (83.44%).

## Reproduction

[7a68072](https://github.com/Kowntaewook/sram-puf-cli/commit/7a680728d2b794d8b6a2a04499d87545041cb31d) fixed the rules and replay procedure. The [primary](../../results/bridge48/ordinary.csv) and [additional](../../results/bridge48/extra.csv) experiments each used 2.4 million allocations per year across two seeds. Among 24 overall, 24 early, 72 exact-stop and 56 additional cells, only the six at 0.5 pp and 48 boards use [conditional draws](../../results/bridge48/rare.csv), 180,000 each. Invalid intervals count as misses. None occurred. Overall, early and cost summaries use ordinary draws only. Costs use the first 1,250 allocations per primary batch.

```sh
python3 src/bridge48.py --group XMC2015
python3 src/bridge48.py --group prior22
python3 src/bridge48.py --group union97
python3 src/bridge48.py --group other79
python3 src/bridge48.py --group total --sample confirm
python3 src/bridge48.py --view historical --focus
python3 src/bridge48.py --view diagnosis --focus
python3 src/bridge48.py --view ablation --focus --format csv
python3 src/bridge48.py --view xmc --method bridge_window --stop 48
python3 src/bridge48.py --view extra --method bridge_window
python3 src/bridge48.py --view budget
python3 src/bridge48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/bridge48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope new-window
```

Inspection and live scoring need only the Python standard library. Replaying the entire study requires NumPy in the [research environment](../../README.md) and a C++17 compiler. The first command regenerates the historical allocations and checks refits against the frozen coefficients.

```sh
python3.12 -B src/bridge48_audit.py --workers 2
python3.12 -B src/bridge48_study.py ordinary --workers 2
python3.12 -B src/bridge48_study.py rare --workers 2
python3.12 -B src/bridge48_study.py extra --workers 2
python3.12 -B src/bridge48_report.py
python3.12 -B -m unittest discover -s tests -p test_bridge48.py
```
