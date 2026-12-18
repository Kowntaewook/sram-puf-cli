# XMC residual correction and independent SRAM validation

[Reports](README.md) · [Korean](../ko/residual48.md) · [Validation plan](validation/RESIDUAL48_PLAN.md) · [Previous study](rank48.md) · [Initial tables](../../results/residual48/) · [XMC follow-up](../../results/residual48/refined/)

**The four previous losses improved, but the early-window fallback failed on independent chips.** The XMC follow-up reduced mean absolute bias by 18.30% and mean RMSE by 5.08% at the same cost and interval width. On AuthentiMem the original protected estimator covered as little as 5.38%. A separate strategy chosen before external evaluation reached at least 98.16% across targets, with substantially wider intervals. Some early stops still fell short of 95%.

## What went wrong in the previous comparison

All [four joint increases](../../results/residual48/historical.csv) occurred on XMC2015 window 02 with complete training, at 0.2 through 0.5 pp. The 0.4 and 0.5 pp estimates coincide. The same four deteriorated under every single-window deletion. These 40 combinations share data.

The rank score chose the blended estimator in 10.06% of allocations, up from 3.53% with switch. Only 11.08% of changed decisions improved the estimate. Their average shift of +0.00898 pp compounded a positive bias. Summed squared bias rose 0.0004784 pp² while variance fell only 0.0000794 pp². The fraction of closer choices was 94.96% with switch, 94.80% with only the new margin, 81.28% with the linear score and 89.20% with the full score. The score change accounts for most of the decline.

With XMC2015 as the source, training RMSE fell 0.000391 pp and the already lower evaluation RMSE fell 0.000455 pp. The mean absolute gap grew 0.000064 pp. Omitting 08, 06 or 07 produced the largest increases. In the [additive decomposition](../../results/residual48/historical_gap.csv), retained training windows 02 and 04 contributed +0.000017 and +0.000029 pp respectively. The four losses explain only part of the gap. Each row assigns a share of the gap change using the change in the window's mean error weighted by its retained cell count. The shares sum to the observed change for each deletion.

## Two XMC replays

The estimand is the average bit mismatch rate over every board in a panel and all 36 pairs of nine starts in that window. Within each cell we calculate the absolute value of mean signed error and the root mean squared error. We then average cells equally. All errors and widths below are in percentage points. Coverage counts intervals containing the full panel mean. Invalid intervals count as misses.

1. We [froze the first rule](https://github.com/Kowntaewook/sram-puf-cli/commit/cee181a80609a17ecfd3381f58c535e3b4fa7e64) before drawing new assignments and scoring external hardware. Start with [protected](../../src/rank48_guard.py). If at least half the reserved boards have a standard deviation between 0.05 and 0.20 pp, strictly, over their 84 three-start scores, retain the shared fallback. Otherwise add a [bounded residual](../../src/residual48_method.py) to the selected center. Standardized features are clipped to ±3 and the adjustment to one quarter of the original half width. The [fit](../../src/residual48_fit.py) uses 2,500 historical draws per cell, both years, old losses and penalties on errors and gap increases. All 53 terms reproduced.
2. In the [first replay](../../results/residual48/summary.csv), mean absolute bias fell from 0.022138 to 0.018638 and RMSE from 0.057039 to 0.054319. Both fell in 114 cells and rose in two. Minimum coverage was 97.7582% across complete fits, 97.2296% across deletions and 99.5784% in the early window. The mean RMSE gaps rose from 0.003800 to 0.003820 and from 0.006323 to 0.006435. We kept these results.
3. We explored slopes and intercepts using only the first XMC replay moments. We [froze the follow-up](https://github.com/Kowntaewook/sram-puf-cli/commit/02bc52884585559aad6dc656c2059711caf2c491) before running new assignments. Rescale the first adjustment by 1.25, add 0.001 pp and reapply the original limit. The fallback stays untouched. This is an exploratory XMC refinement. The independent hardware comparison retains the first rule.

### Results on new assignments

Arrows compare protected with the refined correction on identical assignments. Groups overlap. Rows marked × 10 pool training deletions. Window 01 is a separate check. The two error measures can move in different directions.

| Evaluation group | Cells | Mean absolute bias | Mean RMSE | Both lower / higher | Minimum coverage |
| --- | ---: | ---: | ---: | ---: | ---: |
| total | 176 | 0.022175 → 0.018117 | 0.057035 → 0.054138 | 119 / 4 | 97.8192% |
| loss4 | 4 | 0.090546 → 0.071664 | 0.104794 → 0.087358 | 4 / 0 | 99.1745% |
| other172 | 172 | 0.020585 → 0.016871 | 0.055925 → 0.053365 | 115 / 4 | 97.8192% |
| prior106 | 106 | 0.024342 → 0.019953 | 0.057632 → 0.054925 | 74 / 0 | 97.8192% |
| remaining9 | 9 | 0.046209 → 0.043207 | 0.070650 → 0.068229 | 8 / 0 | 97.9085% |
| new29 | 29 | 0.025661 → 0.016153 | 0.057239 → 0.053102 | 24 / 0 | 98.4510% |
| core128 | 128 | 0.023810 → 0.019823 | 0.058300 → 0.055384 | 87 / 4 | 97.8192% |
| XMC2015 | 88 | 0.027783 → 0.022979 | 0.059703 → 0.056467 | 63 / 0 | 97.8192% |
| XMC2016 | 88 | 0.016567 → 0.013254 | 0.054368 → 0.051808 | 56 / 4 | 97.9085% |
| total × 10 | 1,760 | 0.022979 → 0.018847 | 0.057402 → 0.054435 | 1,201 / 55 | 97.28375% |
| loss4 × 10 | 40 | 0.090831 → 0.071949 | 0.105070 → 0.087664 | 40 / 0 | 98.65225% |
| block_01 | 8 | 0.032666 → 0.032665 | 0.066556 → 0.066557 | 0 / 2 | 99.5862% |

Both errors fell in all four previous losses and all 40 matching deletions. Among the previous 106 wins, 74 improved on both metrics and none worsened on both. Across the [176 complete fits](../../results/residual48/refined/diagnosis.csv) absolute bias fell in 124 and RMSE in 167. Approximate paired bounds with family adjustments separately for bias and MSE supported 118 joint improvements and four joint increases. The corresponding counts across 1,760 deletions were 1,188 and 52.

**All four new losses were on XMC2016 window 02.** The correction overshot a small positive bias. At 0.5 pp the signed bias moved from +0.000631 to −0.024041. The rise in squared bias of 0.000578 pp² exceeded a variance reduction of 0.000459 pp². Both streams showed the four losses. On the separate XMC early window the mean RMSE increased by less than 0.000001 pp. Neither joint loss there cleared both uncertainty bounds.

### What the source refits establish

For each of ten [source deletions](../../results/residual48/refined/sensitivity.csv), compare the mean across retained training cells to the mean across all 64 opposite-year core cells. The gap is the average of the ten absolute differences.

| Source | Mean absolute bias gap | Mean RMSE gap | Maximum RMSE gap | Evaluation absolute bias | Evaluation RMSE |
| --- | ---: | ---: | ---: | ---: | ---: |
| XMC2015 | 0.005971 → 0.004643 | 0.003828 → 0.003673 | 0.005078 → 0.006183 | 0.020463 → 0.017071 | 0.056456 → 0.053830 |
| XMC2016 | 0.009310 → 0.007986 | 0.006364 → 0.006267 | 0.008190 → 0.008255 | 0.028601 → 0.023751 | 0.060848 → 0.057487 |

The mean RMSE gap fell 4.07% for XMC2015 and 1.53% for XMC2016. It fell in eight and five deletions respectively. The maximum gap increased for both sources. Worst evaluation RMSE still fell from 0.058744 to 0.054711 and from 0.061581 to 0.057912. We refit the two base candidates by source and held the residual and fallback fixed. Both XMC panels informed development. These results measure sensitivity to missing training windows. A fully unseen year remains untested.

### Coverage and cost

Each stream uses 600,000 ordinary assignments per panel and window set. Only exact 0.5 pp stops at 48 use conditional sampling, with 90,000 accepted assignments per primary window per stream. Stream minima for the refined rule were 97.8235% and 97.8148% for complete fits, 97.2910% and 97.2765% for deletions, and 99.5967% and 99.5757% for window 01. Pooled one-sided Bonferroni Wilson minima were 97.7727%, 97.2234% and 99.5713% for the three families. There were no invalid intervals. These bounds measure simulation uncertainty on fixed panels.

The [cost audit](../../results/residual48/refined/budget.csv) used 180,000 allocations per panel and ordinary stopping frequencies. The reserved counts are 24, 24, 30 and 36 for targets 0.5, 0.4, 0.3 and 0.2 pp. Each reserved board contributes nine readings. Each additional board up to the observed stop contributes three. Both arms averaged 32.43 and 33.10 boards with a peak of 48. Against fixed46, XMC2015 used 2,252.04 instead of 3,236.26 cycles, saving 30.41%. On XMC2016 the [modeled cost](cost.md) fell from KRW 1,906,056 to 1,359,787, saving 28.66%. The correction preserves the existing savings and the mean width of 0.331028 pp.

## Independent hardware

We used the [AuthentiMem data](https://sourceforge.net/projects/authentimem/files/) from B. M. S. Bahar Talukder, Farah Ferdaus and Md Tauhidur Rahman, [ACM JETC, 2023](https://doi.org/10.1145/3597024). The [inventory](../../results/residual48/audit.csv) covers the common RTNV condition, 5 manufacturers, 23 parts and 15 chips per part. For each chip we compared all 4,194,304 bits in each pair. The full 345-chip mean is 3.693821% on columns 2–10. Columns 11–19 give 3.688540% on the same chips. The documentation identifies columns as individual readings but does not establish collection order. This checks transfer to independent hardware. It cannot isolate the effect of chronological boot order or establish coverage for individual parts.

We drew 48 distinct chips with a common permutation of nine readings, retained the XMC reservation and stop rules, and used two streams of 100,000 allocations per window. The [primary comparison](../../results/residual48/external.csv) uses XMC2015 for source-specific estimators and averages the four targets equally. The last two columns give the worst target and lowest one-sided Wilson bound adjusted across the four targets within each method and window.

| Method on columns 2–10 | Absolute bias | RMSE | Width | Minimum coverage | Lower bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| rank | 0.151152 | 0.891385 | 0.428251 | 5.2275% | 5.1171% |
| guard_shared | 0.551271 | 0.793695 | 0.428251 | 26.7325% | 26.5113% |
| protected | 0.137747 | 0.888938 | 0.428251 | 5.3820% | 5.2700% |
| residual | 0.113325 | 0.867227 | 0.428251 | 6.6445% | 6.5208% |
| mean_same_width | 0.001098 | 0.530101 | 0.428251 | 30.4030% | 30.1729% |
| external_mean | 0.001098 | 0.530101 | 2.705958 | 98.1575% | 98.0889% |

The fallback activated only 1.596% of the time on average, compared with over 99.9% on the original early XMC window. Even on those selected draws coverage was only 31.03–35.19%. Using the shared estimator everywhere also failed. XMC2016 as source gave 5.6405% minimum with protected. This rules out relying on the fallback alone for the new frame.

The separate external strategy averages the reserved board means. For n reserved chips out of N with sample standard deviation s, the half width is `2.58 × s × sqrt(1/n − 1/N)`. This is an empirical multiplier. Changing only the center recovered 30.4030% minimum coverage. Accounting for between-chip variation raised it to 98.1575% with 6.32 times the mean width. All approaches averaged 45.46 chips and 307.38 record reads, with at most 48 chips. No XMC unit price was applied. On columns 11–19 the protected and external minima were 4.6770% and 98.2460%. External mean absolute bias and RMSE were 0.001991 and 0.517429 pp there.

**Conditional coverage still failed.** The registered goal pools all stops at each target. In a [separate breakdown](../../results/residual48/stops.csv) at 0.4 pp, 24-board stops covered 1,030 of 1,370 draws (75.18%) on columns 2–10 and 763 of 1,043 (73.15%) on columns 11–19. On the first window those stops had mean signed error −0.4452 pp and width 2.0110 pp, versus +0.0264 and 2.9770 at 48. Low observed variation both permits early stopping and narrows the interval. At 0.5 pp, coverage at 24 was 93.37% and 93.83%. At 0.3 pp, early groups had at most nine draws each. Empty groups are marked NA. No parameters were changed after inspecting external outcomes.

In the [secondary TalTech P6 stress test](../../results/residual48/stress.csv) the gate activated on every draw. The protected minimum was 0% versus 98.4675% for the external strategy. These 50 previously studied chips are below the live calculator's frame requirement.

## Reproduction

The [CLI](../../src/residual48.py) needs Python 3.11+ and the standard library. Choose `--scope` before measurement, with a frame larger than 96. For XMC specify the source, and optionally the missing training window and `--refined`. Reports use the column label `residual` for the challenger within each replay. The flag selects the second results directory. External calculations use no training source. The JSON example illustrates the input format.

```sh
python3 src/residual48.py --view historical
python3 src/residual48.py --view historical_gap --source XMC2015 --omit block_08
python3 src/residual48.py --group total
python3 src/residual48.py --refined --group total
python3 src/residual48.py --refined --group loss4
python3 src/residual48.py --refined --view diagnosis --chip XMC2016_block_02
python3 src/residual48.py --refined --view omissions --group total --omit any
python3 src/residual48.py --refined --view sensitivity --source XMC2015
python3 src/residual48.py --refined --view temporal --group total
python3 src/residual48.py --refined --view budget
python3 src/residual48.py --view audit
python3 src/residual48.py --view external --source XMC2015 --method protected
python3 src/residual48.py --view external --method external_mean
python3 src/residual48.py --view stops --method external_mean --target-rmse 0.4
python3 src/residual48.py --view stress --method protected --source XMC2015
python3 src/residual48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/residual48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope xmc --source XMC2015 --refined
python3 src/residual48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope external
```

Rebuilding the tables requires [study dependencies](../../requirements.txt), a C++17 compiler and the original [data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download) under `raw/authentimem/`. The [loader](../../src/residual48_external.py) checks its SHA-256, array dimensions and pair counts. Only aggregate tables are distributed. We ran Python 3.12 with NumPy 1.26.4, SciPy 1.13.1 and h5py 3.11.0. Run from the project root.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/residual48_fit.py
python3.12 -B src/residual48_study.py --workers 4
python3.12 -B src/residual48_report.py
python3.12 -B src/residual48_study.py --workers 4 --refined
python3.12 -B src/residual48_report.py --refined
python3.12 -B src/residual48_external.py --data raw/authentimem/data.mat
python3.12 -B -m unittest discover -s tests -p test_residual48.py
```
