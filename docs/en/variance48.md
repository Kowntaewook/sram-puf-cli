# XMC variance and external intervals without manufacturer information

[Reports](README.md) · [Korean](../ko/variance48.md) · [Previous study](strata48.md) · [XMC plan](validation/VARIANCE48_PLAN.md) · [External plan](validation/VARIANCE48_EXTERNAL.md) · [Follow-up plan](validation/VARIANCE48_MIXTURE.md) · [Tables](../../results/variance48/)

**All 11 XMC2015 regressions improved on both errors and variance.** All 2,664 XMC and 72 external stop cells exceeded 95% empirical coverage in the final comparisons. The external follow-up uses two historical score frequencies. Its bias increased when low scores became less common. All studies reuse known devices with new random allocations.

## Minimum coverage by actual stopping count

| Frame | Cells | 24 | 36 | 48 | Minimum adjusted lower bound | ≥95% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| XMC | 2,664 | 97.29% | 97.03% | 97.02% | 96.64% | 2,664 |
| original | 24 | 99.28% | 99.57% | 99.44% | 98.90% | 24 |
| thin_low | 24 | 98.50% | 98.66% | 98.59% | 98.29% | 24 |
| thin_high | 24 | 98.98% | 99.60% | 99.61% | 98.54% | 24 |

Each stop includes 888 [XMC cells](../../results/variance48/stops.csv) or eight [external cells](../../results/variance48/mixture_summary.csv) per scenario. The one-sided Wilson lower bounds use a Bonferroni correction within each XMC family or each 24-cell external scenario, separately per method. They describe simulation uncertainty on these frames. They do not account for model selection or a future production lot.

## Why variance rose in XMC2015 window 11

For starting error e and added displacement u, the variance change is Var(u) + 2 Cov(e,u). The MSE change also includes the change in squared bias. In the [previous replay](../../results/variance48/historical.csv), the covariance was positive in all 20 complete cells of window 11 and nowhere else. In 11 of those cells the positive bias also grew. These cells overlap across targets and stops.

- From refined to strata the 11-cell mean MSE increase was 0.00019732 pp². The displacement variance contributed 0.00013411 and twice the covariance contributed +0.00005693. The squared bias increase was 0.00000628. Higher variance accounted for 96.82%.
- The [new increment](../../src/variance48_method.py) contributed 0.00006552 pp² of variance but twice its covariance with the starting error was −0.00026412. The net variance decrease was 0.00019860 pp². Mean variance fell **7.91%**, absolute bias **13.89%** and RMSE **4.43%** against strata.

The [fit](../../src/variance48_fit.py) uses 93 standardized terms from the existing measurements and 2,800 historical pilot positions per cell with reuse for sparse cells. It penalizes the excess variance on the 11 regressions, joint error increases, and mean and maximum source gaps. The two earlier four-cell groups receive penalties on complete training and on the average over ten deletions. A deletion can still regress. We cap the additional change at 20% of the original half width after fitting. The shared fallback is unchanged. Neither the window identifier nor its reference mean enters the live calculation.

### Paired XMC results

[Fresh assignments](https://github.com/Kowntaewook/sram-puf-cli/commit/614def55175a902ea5eedab5e47b423be13285be) compare strata with variance. Within each cell we compute the absolute value of mean signed error and the root mean squared error, then average cells equally in percentage points. Groups overlap.

| Group | Cells | Mean absolute bias | Mean RMSE | Both lower / higher | Lower variance |
| --- | ---: | ---: | ---: | ---: | ---: |
| loss11 | 11 | 0.010100 → 0.008697 | 0.050890 → 0.048637 | 11 / 0 | 11 |
| loss11 × 10 | 110 | 0.010347 → 0.008945 | 0.051196 → 0.048963 | 110 / 0 | 110 |
| XMC2015 02 | 4 | 0.052502 → 0.040553 | 0.070531 → 0.062183 | 4 / 0 | 0 |
| XMC2016 02 | 4 | 0.002881 → 0.002656 | 0.045989 → 0.045515 | 4 / 0 | 4 |
| prior109 | 109 | 0.017674 → 0.016314 | 0.052508 → 0.051374 | 65 / 4 | 72 |
| complete | 176 | 0.016565 → 0.015590 | 0.052517 → 0.051481 | 94 / 8 | 121 |
| deletion | 1,760 | 0.017426 → 0.016505 | 0.052870 → 0.051840 | 936 / 103 | 1,216 |
| supplement | 1,872 | 0.024872 → 0.023515 | 0.057964 → 0.056853 | 875 / 356 | 1,357 |
| block_01 | 8 | 0.032706 → 0.032711 | 0.066589 → 0.066582 | 2 / 0 | 6 |

Both errors fell against the older refined comparator in the eleven cells as well. Variance was lower than refined in ten. Of the 109 previous gains, 97 still improved on both metrics against refined and none lost both. Among the 176 complete cells there were eight [new joint regressions](../../results/variance48/diagnosis.csv), three in XMC2016 window 08, two each in XMC2015 window 03 and XMC2016 window 06, and one in XMC2015 window 08. The paired intervals for absolute bias and MSE exclude zero in the same direction in 88 of the 94 gains, including all 11 focal cells, and two of the eight regressions.

Against strata, the means across 176 cells fell 5.89% for absolute bias and 1.97% for RMSE. All 40 deletions of the earlier XMC2015 02 losses improved both errors. For XMC2016 02 the count was 26/40 and none lost both. [Maximum RMSE gaps](../../results/variance48/gaps.csv) over ten omissions fell from 0.004850 to 0.004744 pp for XMC2015 and 0.007618 to 0.007133 pp for XMC2016. The gaps compare retained training cells with 64 opposite-year core cells. Only the two underlying candidates are refitted. Both years informed the shared correction.

[Measurement use](../../results/variance48/budget.csv) and mean complete-cell width (0.331014 pp) were identical to strata. Against fixed46, mean power cycles on XMC2015 fell from 3,236.10 to 2,250.22 (30.47%). Modeled cost on XMC2016 fell from KRW 1,906,330 to 1,362,978 (28.50%). Mean counts were 32.40 and 33.18 devices, with 180,000 cost checks per panel.

## External estimates

We used two RTNV windows (columns 2–10 and 11–19) of the same 345 [AuthentiMem](https://sourceforge.net/projects/authentimem/files/) chips. The reference is the retained chips' mean mismatch rate across all 36 pairs of nine records. Only the old adaptive comparator uses manufacturer labels and totals. The [new estimators](../../src/variance48_external.py) see reserved pair means, assigned triples, any reached continuation scores and the plan. Both windows informed development.

**First comparison.** In the [frozen study](https://github.com/Kowntaewook/sram-puf-cli/commit/3c5e8d078086f5d8e6e6ce3f4c6bd090232edeff), shape uses the observed spread, skewness and share of scores below 0.1% with fitted coefficients. Bands uses historical shares below 1%, between 1% inclusive and 3% exclusive, and at least 9%. Both windows had counts 80, 91 and 9 in these bands. All 24 [stop cells](../../results/variance48/external_summary.csv) passed for both methods. After randomly removing 40 of the 80 low-score devices, both failed all eight [ordinary aggregates](../../results/variance48/stress.csv). Minimum coverage fell to 45.23% and 33.73% respectively. We kept those failures.

**Exploratory follow-up.** We [froze partial](https://github.com/Kowntaewook/sram-puf-cli/commit/c6b5ecefbcfcfb82e5bb541b5f645b2444c0c4bb) after the stress test. For reserved mean M, stop-preserving block adjustment D from the [previous study](strata48.md), and observed reserved fractions L below 3% and H at or above 9%, the overall point is

`M + 0.15 D + 3.45 (L − 171/345) − 5.5 (H − 9/345)`.

We removed the separate control below 1%, quartered the midpoint shift and added 0.27 pp to the bands half width. The wider interval trades some precision for protection against changes in composition. Choose the method before measurement. The CLI keeps the overall estimate in `verification_pct` and the interval midpoint in `conditional_center_pct`. Rows ending in `_stop` score the midpoint of the same interval.

### Follow-up on the original panel

The [paired comparison](../../results/variance48/mixture.csv) weights eight window and target combinations equally with natural stopping frequencies in ordinary, and all 24 exact cells equally in stops. The errors and widths are in pp.

| Group | Method | Absolute bias | RMSE | Width | Minimum coverage |
| --- | --- | ---: | ---: | ---: | ---: |
| ordinary | blocks | 0.001738 | 0.425305 | 2.168357 | 97.70% |
| ordinary | adaptive | 0.000608 | 0.343155 | 1.615014 | 97.12% |
| ordinary | bands | 0.000328 | 0.184570 | 0.983815 | 99.06% |
| ordinary | partial | 0.000365 | 0.241987 | 1.523815 | 99.73% |
| stops | blocks | 0.276937 | 0.633806 | 3.055249 | 97.67% |
| stops | adaptive | 0.221823 | 0.501350 | 2.216782 | 96.48% |
| stops | bands | 0.151180 | 0.252657 | 1.035448 | 98.64% |
| stops | partial | 0.040995 | 0.245916 | 1.575448 | 99.28% |
| stops | adaptive_stop | 0.054454 | 0.437239 | 2.216782 | 96.48% |
| stops | partial_stop | 0.038083 | 0.245975 | 1.575448 | 99.28% |

Against adaptive the mean absolute bias, RMSE and width fell **81.52%, 50.95% and 28.93%** with equal stop weights. RMSE and width fell in every original cell. Absolute bias fell in 23, with an increase from 0.000034 to 0.000054 pp at 0.2 pp, 48 chips in columns 11–19. Against the label-free blocks comparator all three fell in every cell. Ordinary mean width fell 5.65% against adaptive. The tiny ordinary bias differences are sensitive to Monte Carlo noise. Average use was unchanged at 45.25 chips and 306.76 records. These counts exclude acquiring historical calibration data. No XMC prices were applied.

### What changes when the sample composition shifts

With true frame fractions l and h, the expected ordinary calibration error under random assignment is `3.45 (l − 171/345) − 5.5 (h − 9/345)`. The block adjustment has zero mean under its admissible permutations. This expectation applies before conditioning on a stop.

- In thin_low, the frame had 131 of 305 below 3% and 9 at or above 9%. Predicted bias was −0.24701 pp and observed mean signed bias was −0.24684 pp. Across exact cells absolute bias rose from 0.14534 to 0.29085 pp against adaptive, although RMSE fell from 0.41796 to 0.36970. Ordinary RMSE rose slightly from 0.33692 to 0.33827.
- In thin_high, we removed four of nine high scores. The fractions were 171/341 and 5/341. Expected bias was +0.08289 pp and observed bias was +0.08154 pp. Across stops both errors fell against adaptive. The ordinary bias remains material.

In the three scenarios, observed coverage for partial ranged from a minimum of 98.50% to nearly 100%. The intervals are conservative. Partial still depends on historical score frequencies. Coverage on new chips or larger shifts is unknown.

### Sampling and reproduction

Use ordinary assignments for frequencies, costs and all-stop estimates. For 0.2 and 0.3 pp at 24 and 36 plus 0.4 pp at 24, use the [conditional sampler](../../src/strata48_rare.py). Per window and stream the first external study used 100,000 ordinary and 6,000 accepted draws per rare cell. The follow-up used 50,000 and 3,000 with two new streams per scenario. For targets 0.5, 0.4, 0.3 and 0.2 pp, reserve 24, 24, 30 and 36 chips respectively. The stopping count k can be smaller than the reservation n. Actual usage is max(n,k) chips and 9n + 3 max(0,k−n) records, with at most 48 chips.

The [CLI](../../src/variance48.py) works offline with Python 3.11+ and its standard library. The live frame must exceed 96 chips. The example illustrates the input format only. External input omits inventory. For XMC supply the training source.

```sh
python3 src/variance48.py --group loss11
python3 src/variance48.py --view historical --family complete --group loss11
python3 src/variance48.py --view diagnosis --group loss11
python3 src/variance48.py --group total
python3 src/variance48.py --group prior109
python3 src/variance48.py --family deletion --group loss11
python3 src/variance48.py --view stops
python3 src/variance48.py --view gaps
python3 src/variance48.py --view budget
python3 src/variance48.py --view external_summary --group stops
python3 src/variance48.py --view stress --change thin_low
python3 src/variance48.py --view mixture_summary --change original --group stops
python3 src/variance48.py --view mixture_summary --change original --group ordinary
python3 src/variance48.py --view mixture_summary --method partial --group 24
python3 src/variance48.py --view mixture --change thin_low --stop 36 --method partial
python3 src/variance48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/variance48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope xmc --source XMC2015
python3 src/variance48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope external --estimator partial
```

Run from the repository root. Full reproduction needs [dependencies](../../requirements.txt), a C++17 compiler and the original [data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download) in `raw/authentimem/`. The loader checks its SHA-256.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/variance48_fit.py
python3.12 -B src/variance48_study.py --workers 4
python3.12 -B src/variance48_replay.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/variance48_mixture.py --data raw/authentimem/data.mat --workers 5
python3.12 -B src/variance48_report.py
python3.12 -B -m unittest discover -s tests -p test_variance48.py
```
