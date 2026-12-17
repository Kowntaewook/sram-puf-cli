# XMC holdout bias at fixed width

[Experiments](README.md) · [Korean edition](../ko/stable48.md) · [Frozen plan](validation/STABLE48_PLAN.md) · [Summary](../../results/stable48/summary.csv) · [Cell diagnostics](../../results/stable48/diagnosis.csv)

**At the same modeled cost and width, with at most 48 boards, mean absolute bias fell 42.7% and mean RMSE fell 4.3% across 176 cells.** Both averages fell in separate year and window exclusion checks. All 176 cells exceeded 95% observed coverage by a wide margin.

## Paired results

We evaluated the verification interval center while leaving the original point estimate and stops unchanged. The reference is the mean bit mismatch rate across every board in the year and all 36 pairs of the nine consecutive starts. We take the absolute value of each cell's signed mean error and compute RMSE within each cell, then average each metric equally across cells. Units are pp.

| Comparison | All 176 absolute bias | All RMSE | Prior 22 absolute bias | Prior 22 RMSE |
|---|---:|---:|---:|---:|
| joint → stable | 0.00926 → 0.00531 | 0.13826 → 0.13227 | 0.02492 → 0.00780 | 0.14132 → 0.13384 |
| omit_year → stable_year | 0.06976 → 0.03563 | 0.12403 → 0.09478 | 0.08803 → 0.02789 | 0.12737 → 0.09447 |
| omit_window → stable_window | 0.04614 → 0.03545 | 0.15634 → 0.14107 | 0.08131 → 0.03682 | 0.17214 → 0.13438 |

- **Full fit.** In the previous 22, absolute bias fell 68.7% and RMSE fell 5.3% on average. Relative to joint, 21 improved in absolute bias, 17 in RMSE and 16 in both. Under year and window exclusion, respectively, 14 and 18 improved in both. The earlier adjusted model defines historical membership only.
- **Six exceptions.** In 2016 window 11 the early aggregate's absolute bias rose from 0.00037 to 0.00220 pp. RMSE increased at all four targets in 2016 window 02 and at 0.3 pp in 2015 window 09. In 2016 window 02, average absolute bias fell from 0.02259 to 0.00356 pp but RMSE rose from 0.11907 to 0.12288 pp.
- **Other 154 cells.** Mean absolute bias fell from 0.00702 to 0.00495 pp and RMSE from 0.13783 to 0.13204 pp. Across 176 cells, 57 worsened on each metric, 76 improved on both and 14 worsened on both. Eleven of those 14 were in 2016 windows 04 and 11. The largest increases occurred in 2016 window 11 at 0.5 pp and 48 boards, with absolute bias rising from 0.00060 to 0.01102 pp and RMSE from 0.12917 to 0.15132 pp.
- **Sensitivity to overfitting.** The increase in average absolute bias over the full fit shrank from 0.06050 to 0.03032 pp for year exclusion and from 0.03688 to 0.03014 pp for window exclusion. With one year left, the new rule switches to a fixed formula. With one window removed from both years, it refits. Both comparisons use controls trained with the same exclusions. In the earlier group of 28 alone, window exclusion raised absolute bias slightly from 0.03916 to 0.03990 pp.
- Each seed showed both averages falling across all 176, the previous 22 and the 72 exact stops in all three comparisons. Both panels and the observed split behavior informed feature, penalty and fallback choices. The allocations reuse the same boards and overlapping windows. Performance on a new year or chip family remains untested.

### What drove the remaining RMSE increases?

Across the four targets in 2016 window 02, mean squared bias fell by 0.000498 pp² while error variance across allocations rose by 0.001383 pp². In 2016 window 11 at 0.5 pp and 48 boards, variance accounted for 0.006090 pp² of the 0.006211 pp² MSE increase. In both cases greater variation across allocations drove the increase.

## Why did bias rise?

We fixed the [22 cells](../../results/stable48/historical.csv) in which joint increased absolute bias over adjusted in the [previous study](moment48.md). The average rose from 0.01373 to 0.02490 pp. The previous simultaneous Monte Carlo bounds supported an increase in 20. Two changes were too small to resolve, 2015 window 07 at 0.2 pp and the early aggregate in 2016 window 11.

- **21 additional cells** include all targets in 2016 windows 02 and 07 and 2015 windows 03 and 10, plus 2015 window 06 at 0.5, 07 at 0.2 and 09 at 0.3–0.5 pp. Average signed bias in 2016 window 07 moved from −0.03748 to −0.05976 pp. In window 02 it reversed from +0.01008 to −0.02250 pp. The old fit protected cells with very small previous bias. Six cells received 85.30% of the squared-bias weight, while all 56 additional cells shared 0.267%. We test the effect below.
- **One early aggregate** in 2016 window 11 at 0.3 pp lost cancellation. At 24 and 36 boards the signed biases were +0.00086 and −0.00449 pp. Both shrank in magnitude to +0.00040 and +0.00101 pp but now had the same sign. Their weighted average moved from −0.00029 to +0.00053 pp.
- **Year exclusion** exposed a difference in the population mean minus the expected sample median. Across the [80 unconditional cells](../../results/stable48/drift.csv), exact probabilities of the middle order statistics give gaps of 0.07357 pp for 2015 and 0.14477 for 2016. The old opposite-year fits added an estimated 0.14592 and 0.07312 pp to the median, respectively. The offsets carried over from the training year, overshooting in 2015 and undershooting in 2016.
- **Window exclusion** combined extrapolation with unstable coefficients. Term 13 is the median across boards of the standard deviation of each board's triple scores. Its expected value in 2016 window 02 averaged 0.03115 across targets, above the 2015 maximum of 0.02521 across windows and targets. Its coefficient changed from +1.13 to −22.57 without 2016 and −14.16 without window 02. On development allocations, omitting window 02 produced −0.21950 pp mean bias in 2016 window 02. Removing this term and refitting reduced the magnitude to −0.13226 pp.

## Which changes helped?

The [development controls](../../results/stable48/ablation.csv) cover the 72 exact stops and 56 additional cells. Early aggregates do not enter training, leaving 21 prior regressions. Equalizing the original weights preserves their sum in each training fold. Entries show mean absolute bias / mean RMSE in pp.

| Method | Full fit, previous 21 | Year exclusion, 128 | Window exclusion, 128 |
|---|---:|---:|---:|
| joint | 0.02611 / 0.14091 | 0.07436 / 0.12676 | 0.04954 / 0.15675 |
| equal | 0.00221 / 0.30155 | 0.07962 / 0.15048 | 0.03287 / 0.27613 |
| drop13 | 0.02626 / 0.14122 | 0.08217 / 0.13309 | 0.04430 / 0.15335 |
| both | 0.00221 / 0.30146 | 0.08621 / 0.15618 | 0.02929 / 0.27664 |
| unguarded | 0.00826 / 0.13385 | 0.08357 / 0.12512 | 0.03812 / 0.14225 |
| stable | 0.00826 / 0.13385 | 0.03572 / 0.09507 | 0.03812 / 0.14225 |

Equal weights greatly reduced bias in the 21 cells but more than doubled RMSE. Removing term 13 alone (drop13) helped window exclusion and hurt year exclusion. Combining both changes retained those limitations.

With two years, the [new fit](../../src/stable48_fit.py) weights exact stops and additional cells 2 to 1, normalized to mean one within the training fold. It constrains term 13 to zero and adds six positive parts of the triple standard deviation above fixed thresholds and 13 products of board deviations from the median with pair and triple distribution summaries. This leaves 60 free coefficients. Using the previous second-moment notation, minimize the weighted average squared cell bias plus 0.0065 times mean per-allocation squared error and 0.00002 times the sum of squared coefficients scaled by their respective feature second moments.

A one-year refit (unguarded) still cannot estimate between-year differences. With one training year the same fixed formula applies in either direction. M and F are the median and mean across reserved boards of their 36-pair averages. R is the [existing weighted residual](../../src/center48_method.py). The center is `M + 0.09 + 0.25 × clip(F − M − 0.09 − 0.7R, −0.4, 0.4)`. This choice depends on training support. The live CLI uses the single two-year vector under joint in the [frozen coefficients](../../src/stable48.json).

## Coverage and cost

Each entry is the minimum over 176 cells. The last two columns give the lower ends of pooled two-sided 95% Wilson intervals and one-sided 95% Bonferroni Wilson lower bounds across 176 cells per method.

| Method | First seed | Confirmation | Pooled | Per-cell lower | Simultaneous lower |
|---|---:|---:|---:|---:|---:|
| stable | 99.019% | 99.023% | 99.021% | 99.008% | 98.998% |
| stable_year | 99.995% | 99.995% | 99.995% | 99.994% | 99.987% |
| stable_window | 98.625% | 98.652% | 98.639% | 98.624% | 98.613% |

- All three methods cleared 95% on observed coverage and adjusted lower bounds in every cell. Excess coverage meant that each passed 0/176 under the earlier two-sided 94.5–95.5% tolerance test. These results apply to the XMC populations and allocation protocol studied. [Diagnostics](../../results/stable48/diagnosis.csv) bound full-fit absolute bias gains using simultaneous normal Monte Carlo bounds on the two sets of 176 signed means. They support 94 decreases and 45 increases, leaving 37 unresolved. Paired Monte Carlo standard errors are provided for differences in signed bias and MSE.
- Average width stayed at 1.02760 pp, retaining 90% of the earlier adjusted width. [Modeled costs](../../results/stable48/budget.csv) use the union of required records for the first 1,250 allocations per primary batch. Relative to fixed46, XMC2016 mean additional cost fell from KRW 629,386 to KRW 85,728, a saving of 86.38%. Total cost fell 28.52%. XMC2015 additional cycles fell from 1,181.87 to 196.49, a saving of 83.37%. The design still specifies 160 bit draws per reserved board.

## Reproduction

After [commit 1e114f4](https://github.com/Kowntaewook/sram-puf-cli/commit/1e114f47ede8ed8d1c27429155e1a0fa3a998277), the [ordinary](../../results/stable48/ordinary.csv) and [additional](../../results/stable48/extra.csv) replays each used 2.4 million allocations per year across two seeds. Of the 24 overall, 24 early, 72 exact-stop and 56 additional cells, only the six 0.5 pp / 48-board cells use [conditional samples](../../results/stable48/rare.csv) of 180,000 each. Overall, early and cost calculations use ordinary draws only. After the freeze the [scalar calculator](../../src/stable48_method.py) adopted the batch half-width formula directly to remove rounding from subtracting the previous interval endpoints. Fitted coefficients and replay results are unchanged.

```sh
python3 src/stable48.py --group total
python3 src/stable48.py --group focus22 --sample confirm
python3 src/stable48.py --group other154
python3 src/stable48.py --group stops
python3 src/stable48.py --view historical --focus
python3 src/stable48.py --view diagnosis --focus
python3 src/stable48.py --view ablation --focus --format csv
python3 src/stable48.py --view drift --chip XMC2016_block_02
python3 src/stable48.py --view xmc --method stable_window --stop 48
python3 src/stable48.py --view extra --method stable_year
python3 src/stable48.py --view ordinary --method stable --stop 48 --target-rmse 0.5
python3 src/stable48.py --view budget
python3 src/stable48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/stable48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24
```

Use the [research environment](../../README.md) and a C++17 compiler. The first command regenerates historical allocations, checks both sets of coefficients and writes the control tables.

```sh
python3.12 -B src/stable48_audit.py --workers 2
python3.12 -B src/stable48_study.py ordinary --workers 2
python3.12 -B src/stable48_study.py rare --workers 2
python3.12 -B src/stable48_study.py extra --workers 2
python3.12 -B src/stable48_report.py
python3.12 -B -m unittest discover -s tests -p test_stable48.py
```
