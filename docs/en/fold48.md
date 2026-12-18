# XMC transfer across years and the seven bias increases

[Reports](README.md) · [Korean edition](../ko/fold48.md) · [First plan](validation/FOLD48_PLAN.md) · [Follow-up plan](validation/FOLD48_FOLLOWUP.md) · [Summary](../../results/fold48/summary.csv) · [Individual results](../../results/fold48/diagnosis.csv)

**The five-term refit reduced the cross-year error gap.** Repeating the original 128 conditions with different random assignments reduced mean absolute bias from 0.08500 to 0.02860 pp and RMSE from 0.11009 to 0.06578 pp. The smaller fit still had 28 joint regressions across all 176 cells. Its initial intervals missed the 95% coverage goal once. On a separate replay the revised radius covered at least 95% in every cell, with a minimum of 95.253% and substantial overcoverage elsewhere.

**When both panels are available, the shared rule is more accurate.** It reduced both errors in 130 cells, including six of the seven previous bias increases. It narrowed intervals by 2.71% on average with minimum pooled coverage of 95.183%. Both methods keep the existing cost savings and 48-board maximum. These checks use repeated allocations on the same XMC records. A future panel could behave differently.

## What the new draws test

The [frozen study](../../src/fold48_study.py) at [4839744](https://github.com/Kowntaewook/sram-puf-cli/commit/4839744c528c0e8f397230840031456a56e47e8d) uses the earlier 48-board plan. For each window the reference value is the panel average mismatch percentage over all 36 pairs of nine consecutive starts. The primary estimator and stopping rule are unchanged. We evaluate the verification center and the fraction of its intervals that contain this reference.

- **Transfer** fits the center and interval radius on just the other year. Compare legacy_excluded → fold_excluded. Both use the same rule for deriving radii. The earlier study evaluated only the excluded center, so its interval here is a newly constructed control. The additional uniform_excluded control removes the previous two-year pilot. Neither the new transfer fit nor its radii use that pilot. The selected terms and tuning choices reflect exploration on both panels.
- **Shared** compares guard_year → fold_year. Both use the two historical panels and neither needs a year identifier at prediction time. The original full and window fits in [guard48](guard48.md) remain unchanged. Choose based on the historical data available before measuring. The two settings answer different questions.

Per panel and stream we used six batches of 100,000 main assignments and six additional batches of the same size, seeded from 20291111 and 20291121. Only the six exact 0.5 pp / 48-board cells use [conditional draws](../../results/fold48/proposals.csv) with 90,000 accepted per stream per cell from 20291131 and 20291141. Overall, early and cost totals keep the ordinary assignments. Invalid intervals count as misses.

**core128** compares the same 72 exact-stop cells and 56 additional-window totals as the earlier refit check. **total** adds 24 main-window totals and 24 early-stop summaries for 176 cells. Each row averages the absolute value of each cell's mean signed error and the cell RMSEs with equal cell weights. All errors, widths and targets use percentage points (pp). Groups overlap and share boards. Counts in the last columns show joint error changes and minimum observed coverage after the change. XMC years in these tables identify the evaluated panel.

## Year-excluded refit on new assignments

| Group | Absolute bias | RMSE | Both lower | Both higher | Min coverage |
|---|---:|---:|---:|---:|---:|
| total | 0.08485 → 0.02701 | 0.10962 → 0.06456 | 145 / 176 | 28 | 94.948% |
| core128 | 0.08500 → 0.02860 | 0.11009 → 0.06578 | 99 / 128 | 27 | 94.948% |
| XMC2015 | 0.13667 → 0.03092 | 0.14980 → 0.06510 | 81 / 88 | 5 | 94.948% |
| XMC2016 | 0.03302 → 0.02309 | 0.06945 → 0.06403 | 64 / 88 | 23 | 98.322% |
| seven | 0.09821 → 0.01380 | 0.11733 → 0.05950 | 7 / 7 | 0 | 99.536% |
| other169 | 0.08429 → 0.02755 | 0.10930 → 0.06477 | 138 / 169 | 28 | 94.948% |
| window02 | 0.16189 → 0.09692 | 0.16780 → 0.10648 | 1 / 1 | 0 | 94.948% |
| prior22 | 0.09000 → 0.02319 | 0.11062 → 0.06346 | 18 / 22 | 4 | 98.322% |
| prior14 | 0.06368 → 0.02774 | 0.09610 → 0.06543 | 10 / 14 | 4 | 99.468% |
| focus6 | 0.03331 → 0.03248 | 0.06468 → 0.06504 | 3 / 6 | 3 | 99.663% |
| focus3 | 0.03916 → 0.00581 | 0.09670 → 0.06241 | 3 / 3 | 0 | 99.884% |
| rare | 0.09111 → 0.02930 | 0.12533 → 0.07308 | 4 / 6 | 2 | 99.437% |

The 128-cell replay reproduces the earlier failure and cuts mean absolute bias by **66.35%** and RMSE by **40.25%**. Over all 176 cells the reductions are **68.17%** and **41.11%**. The two streams separately gave 0.02700 / 0.06458 and 0.02702 / 0.06454 pp. Under the uniform 95-term control, means were 0.08429 / 0.11306 pp. The five-term fit improved both errors against this control in 140 cells.

Against legacy_excluded, 145 joint gains and 28 joint losses each have paired bounds excluding zero for both metrics. Of the 28 losses, 23 came from 2016. In the earlier six the mean RMSE rose **0.56%**. The largest RMSE increase was 0.02204 pp in 2016 / 04 at 0.5 pp and 48 boards. The five-term fit reduces dependence on the training year, with an accuracy cost in some cells. It still has higher mean errors than the shared fit that can use both panels.

### The seven under year exclusion

| Year / window | Target | Stop | Signed bias | RMSE | Coverage |
|---|---:|---:|---:|---:|---:|
| 2015 / 08 | 0.5 | 24 | 0.17162 → 0.00263 | 0.18346 → 0.06051 | 99.710% |
| 2015 / 09 | 0.4 | all | 0.14850 → -0.00497 | 0.15869 → 0.05991 | 99.628% |
| 2015 / 11 | 0.5 | 48 | 0.19298 → 0.04355 | 0.20271 → 0.07610 | 99.536% |
| 2016 / 08 | 0.2 | 36 | 0.05121 → -0.01562 | 0.07009 → 0.05247 | 99.946% |
| 2016 / 08 | 0.2 | 48 | 0.03050 → -0.00615 | 0.05873 → 0.05310 | 99.959% |
| 2016 / 09 | 0.2 | all | 0.06868 → -0.01107 | 0.08305 → 0.05358 | 99.944% |
| 2016 / 11 | 0.4 | 24 | 0.02399 → -0.01262 | 0.06461 → 0.06081 | 99.877% |

These seven were identified on the previous shared rule. All seven improved against the old refit, which itself had large transfer errors.

## Shared rule on new assignments

| Group | Absolute bias | RMSE | Both lower | Both higher | Min coverage |
|---|---:|---:|---:|---:|---:|
| total | 0.00693 → 0.00643 | 0.05374 → 0.05270 | 130 / 176 | 0 | 95.183% |
| core128 | 0.00703 → 0.00639 | 0.05432 → 0.05324 | 98 / 128 | 0 | 95.183% |
| XMC2015 | 0.00973 → 0.00929 | 0.05667 → 0.05552 | 62 / 88 | 0 | 95.183% |
| XMC2016 | 0.00413 → 0.00356 | 0.05082 → 0.04988 | 68 / 88 | 0 | 95.218% |
| seven | 0.00083 → 0.00059 | 0.05036 → 0.04938 | 6 / 7 | 0 | 96.439% |
| other169 | 0.00718 → 0.00667 | 0.05388 → 0.05284 | 124 / 169 | 0 | 95.183% |
| window02 | 0.02134 → 0.01657 | 0.05319 → 0.05185 | 1 / 1 | 0 | 97.351% |
| prior22 | 0.00959 → 0.00947 | 0.05739 → 0.05625 | 14 / 22 | 0 | 95.218% |
| prior14 | 0.00132 → 0.00112 | 0.05168 → 0.05079 | 11 / 14 | 0 | 96.097% |
| focus6 | 0.00267 → 0.00230 | 0.04761 → 0.04692 | 6 / 6 | 0 | 96.125% |
| focus3 | 0.00051 → 0.00037 | 0.05246 → 0.05125 | 3 / 3 | 0 | 97.588% |
| rare | 0.00481 → 0.00440 | 0.05935 → 0.05776 | 4 / 6 | 0 | 95.183% |

Against guard_year, mean absolute bias fell **7.27%**, mean RMSE **1.94%** and width **2.71%**. All 176 RMSEs fell. Absolute bias fell in 130 cells and rose in 46. The paired bounds support 110 reductions and 30 increases in absolute bias, and all 176 reductions in MSE. The largest absolute bias increase was 0.00330 pp in 2015 / 04 at 0.5 pp and 24 boards.

In the earlier 22, all 22 retained joint gains over local_year and 21 over trim_year. In the earlier 14, six and three, all retained joint gains over scale_year. In 2015 / 02 at 0.2 pp, the shared rule reduced absolute bias by 22.34% and RMSE by 2.52% versus guard_year. This same window was the weakest point of the transfer method.

### The seven with shared training

| Year / window | Target | Stop | Signed bias | RMSE | Coverage |
|---|---:|---:|---:|---:|---:|
| 2015 / 08 | 0.5 | 24 | 0.00245 → 0.00169 | 0.05460 → 0.05367 | 97.662% |
| 2015 / 09 | 0.4 | all | -0.00047 → -0.00043 | 0.06107 → 0.05949 | 96.439% |
| 2015 / 11 | 0.5 | 48 | -0.00030 → -0.00032 | 0.06393 → 0.06285 | 98.783% |
| 2016 / 08 | 0.2 | 36 | 0.00097 → 0.00064 | 0.04180 → 0.04087 | 98.532% |
| 2016 / 08 | 0.2 | 48 | 0.00010 → 0.00008 | 0.04271 → 0.04193 | 97.445% |
| 2016 / 09 | 0.2 | all | 0.00120 → 0.00082 | 0.03904 → 0.03830 | 98.312% |
| 2016 / 11 | 0.4 | 24 | 0.00032 → 0.00017 | 0.04939 → 0.04854 | 97.202% |

Mean absolute bias fell **28.52%** and RMSE **1.95%**. Six cells improved on both metrics in each stream. The remaining 2015 / 11 cell at 0.5 pp and 48 boards had a 0.000020 pp absolute bias increase. Its paired interval for bias reduction spans −0.000089 to +0.000089 pp. Five of the seven bias reductions had positive simultaneous lower bounds. In all seven the paired MSE reduction had a positive lower bound. Against the earlier trim_year, only three of seven improved on both metrics.

## Coverage and width in the first study

| Method | Width | Mean coverage | Min coverage | Min simultaneous lower | Cells ≥95% | Cells ≥99% |
|---|---:|---:|---:|---:|---:|---:|
| guard_year | 0.24709 | 97.185% | 95.240% | 95.072% | 176 | 1 |
| fold_year | 0.24038 | 97.072% | 95.183% | 95.006% | 176 | 1 |
| legacy_excluded | 0.28000 | 69.962% | 4.765% | 4.699% | 75 | 18 |
| uniform_excluded | 0.32500 | 73.959% | 9.572% | 9.431% | 83 | 43 |
| fold_excluded | 0.38500 | 99.554% | 94.948% | 94.878% | 175 | 153 |

| Method | First min | Second min | First min simultaneous lower | Second min simultaneous lower | Entire pooled Wilson interval within 94.5–95.5% |
|---|---:|---:|---:|---:|---:|
| fold_year | 95.162% | 95.186% | 94.910% | 94.952% | 5 |
| fold_excluded | 94.945% | 94.950% | 94.846% | 94.852% | 2 |

The shared rule narrowed all 176 cell means and reduced average overcoverage. Applying just the new widths to the previous centers left four cells below target, while just the new centers passed all 176. The limiting pooled case was 2015 / 08 at 0.5 pp and 48 boards (171,329 of 180,000). Its one-sided 95% Bonferroni Wilson lower bound across 176 cells was 95.00584%. Within each individual stream its bound fell short. Only five cells met the stricter proximity test in the last column.

**The original transfer rule missed the coverage goal.** In 2015 / 02 at 0.2 pp the signed bias dropped from +0.16189 to +0.09692 pp, but the symmetric 0.165 pp radius left 60,625 overestimates and four underestimates outside the interval. Coverage was 94.94483% and 94.95033%, pooled 94.94758% (1,139,371 of 1,200,000). The ordinary two-sided Wilson upper bound was 94.98663%. Using only the new center or only its width gave 55.235% and 52.530% coverage there. Across all 176 cells the corresponding miss counts were 39 and 62. The high mean coverage masks this concentrated shortfall.

### How widths are set

For each training year and target, take the largest 98th percentile of absolute error over the 22 training cells and round up to 0.005 pp. Use this fixed radius directly for the transfer method. For targets 0.2, 0.3, 0.4 and 0.5 pp, training on 2015 yields 0.185, 0.195, 0.210 and 0.210 pp. Training on 2016 yields 0.165, 0.175, 0.200 and 0.200 pp. The same calculation uses each control's own errors. A difficult training cell sets the width even for easier cases.

The shared method uses guard_year's width predictor with the updated center, then recalibrates its multipliers on both panels using the [previous rounding procedure](validation/GUARD48_PLAN.md). At 0.5 pp the 24, 36 and 48-board factors changed from 1.12, 1.19, 1.46 to 1.09, 1.15, 1.40. The [calibration table](../../results/fold48/calibration.csv) uses 100,000 historical assignments per ordinary window before filtering by stop and 18,000 conditional draws in each rare cell.

## Separate coverage follow-up

After seeing the 2015 / 02 failure we locked [one amendment](https://github.com/Kowntaewook/sram-puf-cli/commit/f113d1d57b81c2ddd1612a61d2da62bb129fc558) before drawing two more streams. **fold_buffered** adds one 0.005 pp rounding step to the transfer radius at 0.2 pp in both directions. It affects 44 cells. There are no year or window exceptions. The remaining 132 cells retain their original radii. The [follow-up table](../../results/fold48/followup.csv) reports both widths on identical new assignments. The columns for 2015 / 02 refer to target 0.2 pp. All other columns describe the amended method across 176 cells.

| Stream | 02 original | 02 revised | Min coverage | Min simultaneous lower | Cells ≥95% | Lower bound ≥95% |
|---|---:|---:|---:|---:|---:|---:|
| 20300111 | 94.938% | 96.079% | 95.236% | 95.140% | 176 | 176 |
| 20300121 | 94.963% | 96.137% | 95.270% | 95.175% | 176 | 176 |
| pooled | 94.951% | 96.108% | 95.253% | 95.186% | 176 | 176 |

The original radius again failed in the same cell in both streams. Its revised interval covered 1,153,295 of 1,200,000, recovering 13,887 cases. The remaining 46,705 misses include 46,703 overestimates. The new minimum occurred in that window at 0.3 pp (1,143,035 of 1,200,000). No point estimates, stopping decisions or bills changed with the radius. Across these new draws, average absolute bias and RMSE were 0.02701 / 0.06456 pp for either radius.

Mean width went from **0.3850 to 0.3875 pp**. Mean coverage rose from 99.557% to **99.576%**, with 154 cells at or above 99%. One cell had its full Wilson interval within 94.5–95.5%. This is a conservative alternative for source-only training. The shared rule has narrower intervals for these two panels. The repeated randomizations measure sampling uncertainty conditional on these boards. The choice of amendment followed an observed failure and would need testing on an untouched panel.

## Why the previous year refit failed

The earlier 0.08501 pp result came from 128 development cells, with the center refitted once in each direction. The original shared fit used both panels and had mean absolute bias of 0.007028 pp on the same cells. Neither figure measures coverage. For transfer, each training side contained 64 cells for 95 free coefficients. Its matrix of cell means had rank 60. The MSE and ridge terms stabilized the solve but left the fitted center sensitive to differences in board profiles.

[Feature shifts](../../results/fold48/shift.csv) show why the direction mattered. The scaled third moment of pair scores had cell means of 0.094–0.368 in 2016 and 0.431–0.837 in 2015. With 2016 as the training year its coefficient was +0.430. On moving to 2015 this term contributed +0.18941 pp to the change in average signed bias, before offsets from other terms. The first tail frequency of residuals after removing endpoint effects contributed −0.03647 pp. The old center overestimated all 64 cells in 2015. The reduced fit changed the first coefficient to −0.163, contributing −0.07181 pp against a +0.06601 pp change in median error. This is a decomposition of fitted estimates. The data do not identify a physical aging effect.

### Development controls

The [control table](../../results/fold48/ablation.csv) gives the signed bias and RMSE of each center. Each table entry below is mean absolute bias / mean RMSE in pp. Arrows show training year → evaluation year.

| Fit | 2016 → 2015 | 2015 → 2016 | 128 cells |
|---|---:|---:|---:|
| legacy | 0.137309 / 0.150045 | 0.032714 / 0.070233 | 0.085011 / 0.110139 |
| uniform | 0.133143 / 0.148073 | 0.035565 / 0.079002 | 0.084354 / 0.113537 |
| drop | 0.051494 / 0.078830 | 0.035766 / 0.081417 | 0.043630 / 0.080123 |
| weak | 0.028209 / 0.129008 | 0.025010 / 0.176529 | 0.026610 / 0.152769 |
| small | 0.031897 / 0.066040 | 0.025328 / 0.065644 | 0.028613 / 0.065842 |

**legacy** repeats the previous year-exclusion refit, including its historical two-year pilot weights. **uniform** removes those weights. **drop** also removes the two features with disjoint ranges. **weak** uses five coefficients with the previous MSE and ridge penalties, 0.005 and 0.000001. **small** uses the same five with 0.3 and 0.001. The five terms are an intercept, a clipped mean–median signal adjusted for the assigned triple, the scaled third moment of pair scores, and the means of signed and absolute deviations clipped at 0.4 pp. The reduced design has rank five.

The drop in transfer error came with higher training error. Mean absolute bias on the training side rose from 0.003054 to 0.027555 pp. The gap between held-out and training error fell from **0.081957 to 0.001058 pp** for absolute bias and from **0.061031 to 0.000524 pp** for RMSE. In addition, held-out errors themselves fell 66.34% and 40.22%. The weak fit alone reduced bias but increased RMSE.

## Why the seven shared-rule biases increased

The [historical comparison](../../results/fold48/historical.csv) selects all seven from the preceding pooled replay. Signed bias runs from trim_year to guard_year. The last two columns are the absolute bias increase on development draws and its simultaneous lower bound on the previous replay, in pp.

| Year / window | Target | Stop | Previous signed biases | Development change | Paired lower bound |
|---|---:|---|---:|---:|---:|
| 2015 / 08 | 0.5 | 24 | +0.002089 → +0.002442 | +0.000386 | +0.000158 |
| 2015 / 09 | 0.4 | all | +0.000109 → −0.000465 | −0.000066 | −0.000073 |
| 2015 / 11 | 0.5 | 48 | −0.000207 → −0.000258 | −0.000103 | −0.000555 |
| 2016 / 08 | 0.2 | 36 | −0.000859 → +0.000877 | +0.000063 | −0.001341 |
| 2016 / 08 | 0.2 | 48 | +0.000013 → +0.000192 | +0.000018 | −0.000198 |
| 2016 / 09 | 0.2 | all | −0.001016 → +0.001195 | −0.000233 | −0.000104 |
| 2016 / 11 | 0.4 | 24 | +0.000024 → +0.000412 | +0.000039 | +0.000006 |

At both 09 windows and 2016 / 08 at 36 boards the correction crossed zero. In the remaining four it moved an existing bias farther from zero. Only four increases repeated on the development draws. The two 24-board cases had positive paired lower bounds. In 2015 / 08 the triple-profile contribution of +0.471787 pp was nearly canceled by other terms, leaving a +0.000386 pp shift on development data. In 2016 / 11, +0.514604 pp from triple profiles and compensating terms left +0.000379 pp, enough to reverse the sign on development draws. Tiny net differences can change direction between streams.

The previous report added separate margins for two signed means. Here we use the covariance from identical draws. If D and S denote the difference and sum of the signed means, the absolute bias gain is (|S+D| − |S−D|)/2. The sum variance equals twice the sum of individual variances minus the difference variance. We evaluate all four corners of a Bonferroni rectangle covering 352 quantities per comparison, with separate 176-cell bounds for paired MSE differences. These normal approximations measure Monte Carlo error. The historical paired analysis was chosen after seeing the regressions.

For the shared fit, the [training code](../../src/fold48_fit.py) combines the previous two pilots' normalized weights and raises weights wherever development absolute bias increased. It blends 70% common and 30% target-specific fits. Ten iterations give more MSE weight to cells with high RMSE relative to guard_year. No inference step consults the seven cell labels. On those seven development cells the fit without the extra weight gave 0.000640 / 0.049636 pp, one fit without iterative updates gave 0.000448 / 0.048623 pp, and the selected rule gave 0.000484 / 0.049397 pp. The iterations traded a small loss there for lower overall bias (0.006465 → 0.006389 pp), with slightly higher overall RMSE (0.052765 → 0.053262 pp).

## Measurement budget

The [matched costs](../../results/fold48/cost.csv) are identical for guard_year and both new methods on the first 1,250 allocations per primary batch, totaling 180,000 cost evaluations per panel. We kept the initial 24, 30 or 36 reserved boards with nine starts and 160 bit draws per reserved board. Beyond that reservation, only three starts are required per reached slot. The union peaked at 48 boards. [Panel averages](../../results/fold48/budget.csv) compare each with fixed46 including any primary continuation.

| Panel | Mean boards | Total cost | Added cost | Total saving | Added saving |
|---|---:|---:|---:|---:|---:|
| XMC2016 (KRW) | 46.45 → 33.18 | 1,906,271 → 1,363,138 | 629,477 → 86,343 | 28.49% | 86.28% |
| XMC2015 (cycles) | 46.39 → 32.45 | 3,236.41 → 2,253.54 | 1,177.19 → 194.31 | 30.37% | 83.49% |

These are modeled acquisition costs on existing records. XMC2015 has no matching price calibration. The savings compare acquisition plans, and the change in estimator adds no further saving.

## Reproduction

The CLI uses the standard library. For live calculation, `--source XMC2015` means train on 2015 and use that frozen fit for the other year. Use `--source XMC2016` for the reverse. With a source, the default is fold_buffered. Add `--original-radius` to reproduce fold_excluded. Omit the source to use the shared historical fit. Supply the original board plan and the actual stop as in [center48](center48.md). The example input illustrates the format.

```sh
python3 src/fold48.py --group total --method fold_excluded
python3 src/fold48.py --group core128
python3 src/fold48.py --group seven
python3 src/fold48.py --group prior22 --method fold_year
python3 src/fold48.py --group XMC2015 --sample confirm
python3 src/fold48.py --view historical --focus
python3 src/fold48.py --view diagnosis --focus --method fold_year
python3 src/fold48.py --view diagnosis --focus --method fold_excluded
python3 src/fold48.py --view ablation --focus --format csv
python3 src/fold48.py --view shift
python3 src/fold48.py --view calibration --chip XMC2016_block_08
python3 src/fold48.py --view followup --chip XMC2015_block_02 --target-rmse 0.2
python3 src/fold48.py --view followup --sample second --format csv
python3 src/fold48.py --view budget
python3 src/fold48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/fold48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --source XMC2015
python3 src/fold48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24
```

Replaying the study requires NumPy, the XMC aggregates included in the repository and a C++17 compiler. The audit reconstructs the development moments, checks the frozen parameters and regenerates the controls. The report uses the two experimental streams and their pooled counts.

```sh
python3.12 -B src/fold48_audit.py --workers 2
python3.12 -B src/fold48_study.py ordinary --workers 2
python3.12 -B src/fold48_study.py rare --workers 2
python3.12 -B src/fold48_study.py extra --workers 2
python3.12 -B src/fold48_report.py
python3.12 -B src/fold48_followup.py --workers 2
python3.12 -B -m unittest discover -s tests -p test_fold48.py
```
