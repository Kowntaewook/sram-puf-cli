# Composition holdouts and signed corrections

[Korean edition](../ko/shrink48.md) · [Design](validation/SHRINK48_PLAN.md) · [Policy](validation/SHRINK48_POLICY.md) · [CLI](../../src/shrink48.py) · [Results](../../results/shrink48/)

**Both errors fell in all nine targeted cells in each primary stream.** After one composition was removed from training, the new method reduced mean absolute bias by 2.35% and mean RMSE by 0.95% on fresh assignments. The bias gain depends on one composition. Keep this method experimental.

## Why the previous method lost

At the 0.2 pp target and 36-chip stop, all [nine historical losses](../../results/shrink48/history.csv) involved fewer low-scoring chips. Taper already underestimated the panel mean. Select pushed the average signed error from −0.093282 to −0.098235 pp. It applied the last correction 90.19% of the time. The chosen candidate was closer in 43.79% of decisions, against 62.23% for always keeping taper. These percentages give each cell equal weight.

For taper error $e$ and the change $d$ made by select, twice the covariance of $e$ and $d$ accounted for 52.1% of the total MSE increase. The change in squared bias contributed 32.3% and the variance of $d$ contributed 15.6%. The derivative $2E[ed]$ of MSE at zero weight was positive in every cell. Scaling that same correction by any positive constant would still raise MSE in the historical sample.

In [the old exclusion test](../../results/select48/folds.csv), the selector increased mean squared bias by 0.000310 pp² versus margin while variance fell only 0.000231 pp². Four compositions accounted for 98.7% of the net increase in mean absolute bias (`thin_low`, `thin_high`, `middle20`, `upper20`). Each target and stop used seven or eight distinct model and cutoff combinations across eight refits. Searching six models and two grids of 33 cutoffs with only seven retained compositions is a plausible contributor to instability. This comparison cannot isolate its causal effect.

## What changed

The [new estimator](../../src/shrink48_external.py) starts with a pilot-informed rule called `anchor`. At 0.2 pp and 36 chips it can move either way from taper using the observed middle score fraction, level and differences between earlier estimates. A [regularized fit](../../src/shrink48_pilot.py) then adjusts three slopes per target and stop. It penalizes large average shifts within each pilot window. No new measurements, reference means, chip identifiers, composition or manufacturer labels are needed at prediction time. The midpoint retains the margin offset from the new point.

The [plan](../../validation/SHRINK48_PLAN.md) was fixed at `37a62e8` and the [coefficients](../../results/shrink48/parameters.csv) at `5bd094e` before scoring. The pilot control called `never` uses the taper point with the margin interval. The label was clarified after scoring. External `taper` uses its original interval.

## Accuracy on the same draws

[Equal-cell averages](../../results/shrink48/aggregate.csv) compare select with shrink in percentage points. A cell combines composition, record window, target and stop. Natural rows average over actual stopping frequencies within each composition, window and target. Subsets overlap. The last column counts cells where both errors decreased or both increased.

| Comparison | Cells | Absolute bias, previous → new | RMSE, previous → new | Both down / up |
|---|---:|---:|---:|---:|
| 0.2 pp, 36 chips, original losses | 9 | 0.095626 → 0.085196 | 0.224330 → 0.213441 | 9 / 0 |
| Same stop, remaining previous cells | 33 | 0.068464 → 0.075087 | 0.219903 → 0.215727 | 8 / 8 |
| Earlier losses | 35 | 0.086974 → 0.085482 | 0.223609 → 0.221911 | 16 / 14 |
| Original set | 408 | 0.057493 → 0.055767 | 0.214577 → 0.213073 | 208 / 131 |
| Previous set | 504 | 0.053772 → 0.051442 | 0.213216 → 0.211485 | 269 / 139 |
| Two additional compositions | 48 | 0.049380 → 0.048707 | 0.209248 → 0.207444 | 24 / 19 |
| All external exact stops | 552 | 0.053390 → 0.051204 | 0.212871 → 0.211133 | 293 / 158 |
| Natural stops | 184 | 0.053732 → 0.049193 | 0.192274 → 0.189960 | 107 / 53 |

Across 552 external cells the mean improvements were 4.09% and 0.82%. [Paired simultaneous intervals](../../results/shrink48/pairs.csv) supported 246 joint wins and 114 joint losses against select. Against taper, joint losses rose from 31 to 91, including 76 new ones. The two [new compositions](../../results/shrink48/compositions.csv) split in direction. Both means improved in `low10_middle9_upper1` and worsened in `low1_middle10_upper9`.

The anchor alone averaged 0.051001 and 0.211941 pp over 552 cells. Fitting slopes reduced RMSE but raised absolute bias compared with the anchor. Within the nine it improved the joint win count against taper from eight to nine, while RMSE changed from 0.213266 to 0.213441 pp. The fixed rule accounts for much of the recovery.

## Independent draws for the rare stop

No ordinary draw reached 0.2 pp and 36 chips. Each composition and window used two streams of 50,000 ordinary draws. Each of five rare cells instead used 3,000 independently conditioned draws per stream for exact-stop scoring. Conditional draws never enter cost or natural rates.

In the primary nine, taper averaged 0.090762 and 0.218902 pp. Simultaneous bounds supported six joint wins against taper and eight against select. One bias gain over taper was only 0.000029 pp. In the other 33, mean absolute bias rose 9.67% against select. Both windows of `upper20` and `low5_upper15` now lost to taper.

A [post-primary repeat](../../results/shrink48/repeat.csv) fixed at `7318f20` used another 18,000 conditional draws per cell on the nine and those four. All nine improved against both comparators again, with eight supported against each. The weak case was `low12_middle6_upper2`, records 11–19. All four new losses had positive taper bias and the adjustment moved the mean further up. Three still lost on both metrics to taper and four to select. This targeted check used its own 26-comparison family and stayed separate from the primary results.

## Leaving out a composition

Remove both windows from both pilot batches, then refit select and shrink separately. [The 192 comparisons](../../results/shrink48/fold_summary.csv) use the same draws for both methods. Each of the last three rows is part of the fresh-assignment total.

| Refit sample | Cells | Absolute bias, previous → new | RMSE, previous → new | Both down / up |
|---|---:|---:|---:|---:|
| Original pilots | 192 | 0.073200 → 0.071446 | 0.222132 → 0.219999 | 96 / 51 |
| New assignments | 192 | 0.073267 → 0.071547 | 0.222300 → 0.220189 | 94 / 52 |
| 24 chips | 64 | 0.079514 → 0.077186 | 0.243909 → 0.242820 | 37 / 13 |
| 36 chips | 64 | 0.078540 → 0.077532 | 0.228940 → 0.225648 | 31 / 18 |
| 48 chips | 64 | 0.061748 → 0.059924 | 0.194051 → 0.192099 | 26 / 21 |

The [RMS prediction change under refitting](../../results/shrink48/sensitivity.csv) fell from 0.007620 to 0.001575 pp. This 79.3% reduction measures sensitivity to the omitted composition. The increase in mean absolute bias relative to full fitting fell from 0.001253 to 0.000201 pp. The RMSE increase fell from 0.001009 to 0.000121 pp.

Both means rose for `thin_high`, `random20` and `upper20`. A post hoc influence check removed `middle20` from the summary of the eight existing folds. Across the other 168 cells mean absolute bias then rose from 0.073459 to 0.074045 pp while RMSE fell from 0.224761 to 0.223532 pp. Only the final fitted stage was held out. The base models, anchor design and penalty strengths used historical evidence. Overlapping panels and fresh random assignments do not establish transfer to new chips.

## Coverage and cost

All 3,216 pooled exact cells and both individual streams cleared 95% empirical coverage. The one-sided Wilson bounds use 0.05 divided by 3,216. The [separate 192 refit cells](../../results/shrink48/refit_stops.csv) had a pooled minimum of 97.33% and adjusted minimum of 96.51%. These checks quantify Monte Carlo uncertainty for recorded panels.

| Panel | Stop | Cells | Min coverage | Min adjusted lower bound | Mean width |
|---|---:|---:|---:|---:|---:|
| XMC | 24 | 888 | 96.05% | 95.91% | 0.30292 |
| XMC | 36 | 888 | 95.84% | 95.64% | 0.30803 |
| XMC | 48 | 888 | 95.78% | 95.27% | 0.30996 |
| AuthentiMem | 24 | 184 | 97.35% | 96.34% | 1.24500 |
| AuthentiMem | 36 | 184 | 97.33% | 96.32% | 1.19750 |
| AuthentiMem | 48 | 184 | 97.63% | 97.28% | 1.10000 |

The external width stayed at 1.18083 pp on average, 5.28% below taper. Mean coverage was 99.15%, so overcoverage remains. Ordinary draws averaged 45.10 chips and 306.29 reads. The cap stayed at 48, including reserved chips. The 288 [XMC cost rows](../../results/shrink48/cost.csv) matched select. Against fixed46, XMC2015 used 30.45% fewer cycles and XMC2016 modeled cost fell 28.45%.

## Reproduction

Run from the repository root with Python 3.11 or newer. The CLI uses the standard library.

```sh
python3 src/shrink48.py --view aggregate --group focus9
python3 src/shrink48.py --view aggregate --group other33
python3 src/shrink48.py --view aggregate --cohort combined
python3 src/shrink48.py --view aggregate --cohort combined --group ordinary
python3 src/shrink48.py --view history --format csv
python3 src/shrink48.py --view repeat --group focus9 --reference taper
python3 src/shrink48.py --view fold_summary --sample pilot --change all
python3 src/shrink48.py --view fold_summary --change all
python3 src/shrink48.py --view fold_summary --group without_one --change middle20
python3 src/shrink48.py --view sensitivity --change all
python3 src/shrink48.py --view external_stops --method shrink
python3 src/shrink48.py --view refit_stops --method shrink_refit
python3 src/shrink48.py --view stops --method shrink
python3 src/shrink48.py --view budget
python3 src/shrink48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/shrink48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
```

Full regeneration requires the [scientific dependencies](../../requirements.txt), C++17 and the original [AuthentiMem file](https://sourceforge.net/projects/authentimem/files/data.mat/download). External sampling supports a slower `--portable` path. Optimization may vary with library versions.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/shrink48_study.py --workers 3
python3.12 -B src/shrink48_pilot.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/shrink48_mixture.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/shrink48_report.py
python3.12 -B src/shrink48_repeat.py --data raw/authentimem/data.mat --workers 5
python3.12 -B -m unittest discover -s tests -p test_shrink48.py
```
