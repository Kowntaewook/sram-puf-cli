# XMC bounded deviations and predicted absolute error

[Reports](README.md) · [Korean edition](../ko/trim48.md) · [Frozen plan](validation/TRIM48_PLAN.md) · [Summary](../../results/trim48/summary.csv) · [Individual results](../../results/trim48/diagnosis.csv)

**All six previous regressions improved on both absolute bias and RMSE.** With a maximum of 48 boards and unchanged acquisition cost, mean interval width fell by 11.30% for the full fit, 13.96% for the shared year rule and 10.11% for the window check. All 176 cells per scope reached at least 95% empirical coverage on both streams. Pooled coverage averaged 98.17–98.56%, so appreciable overcoverage remains.

## Six historical regressions on fresh allocations

Each arrow compares local_year to trim_year under identical assignments. Target, absolute bias, RMSE and width are in percentage points (pp). The last column gives the new observed coverage. The shared year rule was developed on both panels.

| Window | Target | Stop | Absolute bias | RMSE | Width | Coverage |
|---|---:|---:|---:|---:|---:|---:|
| 04 | 0.2 | 48 | 0.01807 → 0.00694 | 0.06606 → 0.05537 | 0.33888 → 0.31012 | 99.334% |
| 04 | 0.2 | all | 0.02004 → 0.01159 | 0.06701 → 0.05604 | 0.33830 → 0.30681 | 98.998% |
| 04 | 0.3 | 48 | 0.02003 → 0.00842 | 0.07231 → 0.06186 | 0.36936 → 0.33069 | 99.123% |
| 04 | 0.4 | 48 | 0.01827 → 0.01040 | 0.07955 → 0.07161 | 0.41338 → 0.35569 | 98.620% |
| 04 | 0.5 | 36 | 0.01802 → 0.01045 | 0.07979 → 0.07142 | 0.41228 → 0.35186 | 98.526% |
| 11 | 0.3 | 48 | 0.00320 → 0.00165 | 0.06695 → 0.05963 | 0.36939 → 0.33648 | 99.759% |

On each stream, all six cells had lower absolute bias and RMSE than both local_year and the earlier scale_year. Against local_year the pooled reductions in mean absolute bias, RMSE and width were **49.35%, 12.91% and 11.15%**, respectively. The smallest simultaneous lower bound on the absolute bias reduction was 0.000682 pp. These bounds combine normal Monte Carlo margins on the signed means with a Bonferroni adjustment over 352 means per scope. The two methods used the same assignments.

## What carried over

Each cell has equal weight. Counts of joint gains and losses refer to the preceding local method. The comparisons against scale and narrow use the original group definitions.

| Method | Group | Mean absolute bias (pp) | Mean RMSE (pp) | Both lower | Both higher |
|---|---|---:|---:|---:|---:|
| trim | total | 0.00039 → 0.00033 | 0.07877 → 0.07625 | 90 / 176 | 14 |
| trim_year | total | 0.02099 → 0.01946 | 0.07690 → 0.06832 | 117 / 176 | 1 |
| trim_year | focus6 | 0.01627 → 0.00824 | 0.07195 → 0.06265 | 6 / 6 | 0 |
| trim_year | window04 | 0.01889 → 0.00956 | 0.07294 → 0.06326 | 5 / 5 | 0 |
| trim_year | focus3 | 0.00106 → 0.00081 | 0.07385 → 0.06754 | 2 / 3 | 0 |
| trim_year | prior14 | 0.01016 → 0.00590 | 0.07300 → 0.06501 | 11 / 14 | 0 |
| trim_year | other8 | 0.00558 → 0.00415 | 0.07379 → 0.06678 | 5 / 8 | 0 |
| trim_year | other170 | 0.02115 → 0.01986 | 0.07708 → 0.06852 | 111 / 170 | 1 |
| trim_year | XMC2015 | 0.02687 → 0.02625 | 0.07885 → 0.07110 | 52 / 88 | 1 |
| trim_year | XMC2016 | 0.01511 → 0.01267 | 0.07496 → 0.06554 | 65 / 88 | 0 |
| trim_window | total | 0.02017 → 0.01965 | 0.07293 → 0.06939 | 94 / 176 | 7 |
| trim_window | prior22 | 0.02375 → 0.02242 | 0.07550 → 0.07218 | 15 / 22 | 0 |

- Under the shared rule, mean absolute bias and RMSE fell 7.27% and 11.16% overall. Both fell in 117 cells. Both increased only for XMC2015 window 02, 0.2 pp overall. In the original 14, RMSE fell in all 14 and absolute bias fell in 11. All 14 improved on both errors against scale_year, including the three earlier window 11 cells. In those three, two improved on both versus local_year.
- Window exclusion retained all 22 previous joint improvements versus narrow_window. Relative to local_window, mean absolute bias and RMSE fell 5.60% and 4.39% across those 22. Applying the shared year rule to those same cells increased mean absolute bias by 21.38% versus local_year even as RMSE fell. Across the six rare stops, window-exclusion mean absolute bias edged up from 0.007363 to 0.007377 pp.
- The largest increases in both metrics under window exclusion occurred in XMC2015 window 02 at 0.2 pp overall. Absolute bias rose 0.00567 pp and RMSE rose 0.00273 pp.
- Across all 176 cells the full fit reduced mean absolute bias by 14.05% and RMSE by 3.20%. The small full-fit bias estimates have considerable Monte Carlo uncertainty. Only two individual absolute bias gains had positive simultaneous lower bounds. On XMC2016 alone mean absolute bias rose from 0.000253 to 0.000263 pp. In window exclusion the overall reductions were 2.56% and 4.86%.

## Width and empirical coverage

The control rescales the preceding width using the new center's errors. The wider share averages the fraction of individual intervals wider than local within each cell. The final column counts cells with at least 99% observed coverage.

| Method | Width (pp) | Reduction | Rescaled (pp) | Extra reduction | Wider share | Cells ≥99% |
|---|---:|---:|---:|---:|---:|---:|
| trim | 0.39971 → 0.35455 | 11.30% | 0.38992 | 9.07% | 28.01% | 104 → 33 |
| trim_year | 0.38750 → 0.33340 | 13.96% | 0.37200 | 10.38% | 17.90% | 118 → 62 |
| trim_window | 0.37803 → 0.33981 | 10.11% | 0.36669 | 7.33% | 27.18% | 107 → 71 |

The following entries are minima across 176 cells per method. The width-only calculation applies the new predicted widths to the old centers. The last column gives the one-sided 95% Bonferroni Wilson lower limit over 176 cells within each scope.

| Method | Previous | Center only | Width only | Rescaled | Both changes | Simultaneous |
|---|---:|---:|---:|---:|---:|---:|
| trim | 95.332% | 95.868% | 94.483% | 95.425% | 95.322% | 95.255% |
| trim_year | 95.457% | 96.140% | 93.963% | 95.215% | 95.579% | 95.514% |
| trim_window | 95.495% | 96.026% | 95.396% | 95.315% | 95.487% | 95.421% |

| Method | First stream minimum | Second stream minimum | Min. pooled Wilson lower limit | Mean coverage | Entire Wilson interval within 94.5–95.5% |
|---|---:|---:|---:|---:|---:|
| trim | 95.335% | 95.309% | 95.284% | 98.588% → 98.170% | 3 |
| trim_year | 95.606% | 95.552% | 95.542% | 98.831% → 98.501% | 0 |
| trim_window | 95.497% | 95.477% | 95.450% | 98.861% → 98.562% | 0 |

Cell-average width fell in 150, 174 and 168 cells. Replacing width alone left 4, 13 and 0 cells below 95%. Pooled coverage was lowest in XMC2016 window 10 at 0.5 pp for the full fit and in XMC2015 window 02 at 0.4 and 0.5 pp for the shared and window rules. Every cell cleared the simultaneous lower limit check in both streams. Only three full-fit cells passed the stricter proximity test and none did for the two other scopes. Each reserved count still uses the largest calibration ratio across cells, and the symmetric intervals retain margin on the less variable side of a skewed error distribution.

## Measurement cost

All matched [cost samples](../../results/trim48/budget.csv) used the same measurement plan under local and trim. The peak was 48 boards, with 160 bit draws per reserved board. Mean usage was 33.18 boards on XMC2016 and 32.41 on XMC2015. Relative to fixed46, modeled XMC2016 total cost fell from KRW 1,906,318 to KRW 1,362,987 (28.50%) and incremental cost from KRW 629,274 to KRW 85,943 (86.34%). XMC2015 incremental measurement cycles fell from 1,181.45 to 196.43 (83.37%). Estimates use the first 1,250 allocations per primary batch, repeated over windows and targets.

## Why the five regressions clustered in window 04

The [historical comparison](../../results/trim48/historical.csv) fixes the six cells before any new assignments. From scale_year to local_year the mean absolute bias rose 27.75% from 0.01265 to 0.01617 pp. RMSE fell 4.26% because the decrease in variance outweighed the increase in squared bias in every cell.

The five window 04 cells contributed **96.79% of the summed absolute bias increase**. Their mean signed error was already positive and rose from +0.01469 to +0.01877 pp. The previous update was 0.001 + 0.003 I(stop 24) − 0.004 I(stop 36) − 0.04 L − 0.12 T, where L is a bounded difference of the board mean and median adjusted for the assigned triple and T is the mean scaled third moment of the 84 triple scores on each board.

| XMC2016 window | Target | Stop | Change in signed bias on previous replay (pp) | Signal term on development data | Triple term on development data |
|---|---:|---:|---:|---:|---:|
| 04 | 0.5 | 36 | +0.001715 | −0.001169 | +0.005841 |
| 04 | 0.4 | 48 | +0.006428 | −0.000233 | +0.005679 |
| 04 | 0.3 | 48 | +0.004657 | −0.000253 | +0.003881 |
| 04 | 0.2 | Overall | +0.003890 | +0.000127 | +0.001776 |
| 04 | 0.2 | 48 | +0.003704 | +0.000042 | +0.002642 |
| 11 | 0.3 | 48 | −0.000677 | −0.001436 | −0.000238 |

In window 04, negative triple skew raised the center. In window 11, the bounded signal drove an existing underestimate further down. The table separates the two samples and omits the intercept and stop terms. The [decomposition](../../results/trim48/ablation.csv) includes them. The overall 0.2 pp cell sums unnormalized moment matrices from all three ordinary stops. It overlaps with the 48-board cell. This explains the estimator response. The physical origin of the skew remains unknown.

On historical development allocations, reducing the magnitude of the triple coefficient from 0.12 to 0.08 reduced six-cell mean absolute bias from 0.01622 to 0.01511 pp but increased the other eight from 0.00557 to 0.00573 pp. Under the new shared rule, replacing the two bounded terms with their development averages raised mean absolute bias from 0.00813 to 0.00934 pp for the six and from 0.00409 to 0.01098 pp for the eight. This is a fixed-coefficient ablation.

## Why mean coverage exceeded 98.5%

The [old widths](../../results/trim48/calibration.csv) inherited one safety factor per scope and reserved count. Across cells the median 95th percentile of absolute error divided by half width was 0.735, 0.741 and 0.729, but maxima were 0.984, 0.980 and 0.980. In the six year-rule cells this ratio was 0.694–0.764. Uniform reductions to the median would put the most demanding cells at risk. At 0.3 pp in XMC2016 window 07, all 4,507 development misses for the shared rule were underestimates. At 0.2 pp in XMC2015 window 02, 4,061 of 4,093 misses were overestimates. The new width responds to the size of error in either direction and stays symmetric about the reported center.

## Method and interpretation

- For each reserved board compute the average of its 36 pair scores across nine starts. Subtract the median of the reserved board averages. Limit each difference symmetrically at 0.1, 0.2, 0.4, 0.8, 1.6 and 3.2 pp, then average the signed and absolute values. The [full fit](../../src/trim48_fit.py) adds these twelve terms to the prior 84. The shared rule uses the two summaries at 0.4 pp, reweights the signal, shape and tail terms, and accounts for the target and stop.
- Both years informed feature selection, penalties and the shared vector. We explored constrained adjustments to the preceding rule using historical errors, protecting the six regressions and earlier groups, then rounded the selected weights. The same [fixed vector](../../src/trim48_method.py) is used in both year directions. For window sensitivity, 60% comes from the preceding local fit excluding that window in both years and 40% from the shared vector. The live new-window mode blends the local model trained on all available historical windows with the same shared vector.
- For each scope a ridge regression predicts absolute error relative to the bridge half width from 102 observed inputs. These include the 96 features, interquartile range, absolute limited signal, center shift, distance of the shift from 0.1 pp, absolute mean–median gap and absolute assigned-triple residual. Fit on 2,500 ordinary allocations per panel across ten windows and four targets. The scale regression includes both years and all windows. Clip the prediction to 0.10–0.42. Multiply by the bridge half width and a factor for 24, 30 or 36 reserved boards. The [audit](../../src/trim48_audit.py) takes the largest cell 95th percentile of absolute error divided by predicted error, rounds up in steps of 0.04 and adds one step. The recalibrated control applies the same procedure to the preceding half width in steps of 0.01.
- [c7e0e30](https://github.com/Kowntaewook/sram-puf-cli/commit/c7e0e30724b63f10aaeebf898f9211c73f7bc96b) froze the rule and evaluation before the new draws. Two streams use 1.2 million ordinary allocations per panel for the primary windows and 1.2 million for the additional windows. We halved batch size to reduce memory use. All methods use matching allocations. The 176 overlapping cells include 24 overall, 24 early, 72 exact stops and 56 additional overall cells. For only the six exact 0.5 pp, 48-board cells we use [180,000 accepted draws](../../results/trim48/rare.csv) apiece. Overall, early and cost summaries use only ordinary draws.
- The reference is the panel mean of all pair scores. Bias and RMSE refer to the verification center. The stopping estimate and decisions are unchanged. These are sensitivity comparisons on the same panels with new randomized assignments. The year label denotes a shared formula with no year identifier. Its parameters reflect development work on both years. Coverage on unseen hardware, an independent year, or exact stops of additional windows remains untested.

## Reproduction

The CLI uses the Python standard library. Choose the scope before measuring.

```sh
python3 src/trim48.py --group focus6 --method trim_year
python3 src/trim48.py --group focus3
python3 src/trim48.py --group other8
python3 src/trim48.py --group prior22
python3 src/trim48.py --group prior14
python3 src/trim48.py --group rare
python3 src/trim48.py --group total --sample confirm
python3 src/trim48.py --view historical --focus
python3 src/trim48.py --view diagnosis --method trim_year --focus
python3 src/trim48.py --view ablation --focus --format csv
python3 src/trim48.py --view xmc --method trim_window --stop 48
python3 src/trim48.py --view extra --method trim_year
python3 src/trim48.py --view calibration --chip XMC2016_block_07
python3 src/trim48.py --view budget
python3 src/trim48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/trim48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope new-year
```

The replay requires NumPy in the [research environment](../../README.md) and a C++17 compiler. The audit reconstructs the historical moments, checks the frozen vectors and factors and writes the decomposition and calibration tables.

```sh
python3.12 -B src/trim48_audit.py --workers 2
python3.12 -B src/trim48_study.py ordinary --workers 2
python3.12 -B src/trim48_study.py rare --workers 2
python3.12 -B src/trim48_study.py extra --workers 2
python3.12 -B src/trim48_report.py
python3.12 -B -m unittest discover -s tests -p test_trim48.py
```
