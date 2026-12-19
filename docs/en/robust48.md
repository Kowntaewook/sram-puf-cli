# Refitting the correction after removing chip groups

[Korean edition](../ko/robust48.md) · [Plan](validation/ROBUST48_PLAN.md) · [First policy](validation/ROBUST48_POLICY.md) · [Follow-up](validation/ROBUST48_FOLLOWUP.md) · [Calibration](validation/ROBUST48_AUGMENTED.md) · [CLI](../../src/robust48.py) · [Results](../../results/robust48/followup/)

**Across 200 natural stopping conditions, mean absolute bias fell by 0.43% and mean RMSE by 0.08% relative to natural.** With two compositions omitted from fitting, the corresponding reductions were 2.59% and 0.165% in 56 matched cells. The schedule and interval widths stayed fixed. This exploratory replay reused recorded chips. Both errors went up in 56 of the 200 primary cells.

## Why the earlier errors increased

The [previous guard to natural comparison](natural48.md) defines the groups for every replay. The [historical decomposition](../../results/robust48/followup/history.csv) and [matched comparisons](../../results/robust48/followup/matched.csv) separate three effects.

1. **The 48 joint losses at natural stopping** came from seven compositions. The two upper-score depletion cases thin_high and upper20 each contributed all eight of their cells. In the [previous 48-chip formula](../../src/natural48_external.py), the middle-fraction and estimate-level terms each push upward when their inputs fall below 29% and 3.7%, respectively. Guard already overestimated the mean in all 48. Natural raised mean signed bias from +0.054883 to +0.059243 pp. Applying only the 48-chip adjustment reproduced all 48 losses. Applying only the early adjustment reproduced three. Stops at 48 contributed 0.169710 of the summed 0.209252 pp rise in absolute bias (81.1%). The increase in summed squared bias of 0.021345 pp² outweighed a variance reduction of 0.007375 pp². Both streams reproduced all 48 directions, with simultaneous support for 43.
2. **At 24 chips**, the 0.5 pp target contributed 0.015075 of the summed 0.017020 pp net increase in absolute bias (88.6%). The earlier rule used the fractions of middle scores and scores at or above 9%, as well as the estimate level. Mean signed bias moved from −0.006942 to −0.002767 pp, closer to zero. Absolute bias increased in all 24 initially positive cells, adding 0.107759 pp in total. The 26 initially negative cells saved 0.092684 pp on balance. The remainder of the increase came from the 0.2 pp target. The 0.3 and 0.4 pp estimates were unchanged.
3. **The 3.73% increase after two omissions** mostly reflects the evaluation mix. On the same 56 cells, the absolute bias gap between natural and guard was +0.002297 pp for the full fit, +0.002300 for one omission and +0.002300 for two. The eight middle20 cells absent from the double comparison favored natural by 0.010977 pp on average. Changing the fitted slopes had little additional effect.

## First attempt and revised calibration

The first attempt fit the 25 historical compositions directly. On streams 21405011 and 21405021, [absolute bias at 24](../../results/robust48/aggregate.csv) rose from 0.051288 to 0.051335 pp. [Refitting after two omissions](../../results/robust48/matched.csv) raised absolute bias from 0.063923 to 0.070199 pp and RMSE from 0.203605 to 0.205266 pp. Omitting thin_low, an extreme depletion of low scores, raised its absolute bias from 0.117986 to 0.149870 pp. The CLI retains this run under `--initial`.

For the follow-up, we generated two sets of removals for each of 25 score-based patterns, giving 50 training compositions. We used the same board mask across both windows. None matched any of the 33 evaluation masks exactly. Each training composition and window shared 18,000 ordinary allocations across the four targets. We weighted the seven common target and stop pairs by observed frequency and increased the penalty on large adjustments from 0.12 to 0.6.

In common cells we mix 75% natural and 25% of the estimate with the last slopes set to zero. Two sets of 22 coefficients use observed score fractions, mean, standard deviation and related terms, one set for early stops and one for 48. Five rare pairs use [fixed offsets](../../validation/ROBUST48_AUGMENTED.md). For rare pairs with a target of at least 0.3 pp we add the offset directly to natural. Live calculations use no manufacturer, composition label, future observations or population mean. See the [equations](../../METHODS.md) and [training code](../../src/robust48_augmented.py).

## Paired comparison of natural and robust

We froze the follow-up at b2d6a23 before scoring streams 22005011 and 22005021. The 200 primary cells are 25 compositions × two boot windows × four targets. We separate two earlier balanced compositions, four held back until the first trial and two held back until the follow-up. Each stream used 50,000 ordinary draws per composition and window. Natural stopping pools ordinary errors over the stops actually reached. Only stop-specific estimates use the separate 3,000 conditional draws per rare pair in each stream.

Within each cell we computed absolute mean error and the square root of mean squared error, then averaged cells equally. Units are percentage points (pp). The last column counts cells where both metrics decreased or both increased. Some groups overlap.

| Group | Cells | Absolute bias | RMSE | Both down / up |
|---|---:|---:|---:|---:|
| Natural stops | 200 | 0.050689 → 0.050469 | 0.188895 → 0.188741 | 58 / 56 |
| Previous joint losses | 48 | 0.059058 → 0.056041 | 0.169743 → 0.169378 | 13 / 10 |
| Other natural cells | 152 | 0.048045 → 0.048710 | 0.194943 → 0.194856 | 45 / 46 |
| Stop at 24 | 200 | 0.051472 → 0.050915 | 0.232186 → 0.231948 | 104 / 81 |
| 24 at target 0.5 | 50 | 0.049441 → 0.048613 | 0.250679 → 0.249866 | 22 / 14 |
| Stop at 36 | 200 | 0.055077 → 0.054183 | 0.214909 → 0.212527 | 96 / 56 |
| Stop at 48 | 200 | 0.050271 → 0.050128 | 0.180948 → 0.180853 | 54 / 59 |
| All prior exact cells | 600 | 0.052274 → 0.051742 | 0.209348 → 0.208443 | 254 / 196 |
| Earlier 146 | 146 | 0.068985 → 0.069276 | 0.208337 → 0.207679 | 62 / 46 |
| Balanced pair | 16 | 0.025261 → 0.026978 | 0.179609 → 0.179442 | 5 / 7 |
| First four challenges | 32 | 0.063392 → 0.063253 | 0.183883 → 0.182844 | 14 / 11 |
| Last two challenges | 16 | 0.014520 → 0.014500 | 0.172701 → 0.172086 | 5 / 4 |
| All compositions | 264 | 0.048495 → 0.048415 | 0.186743 → 0.186453 | 82 / 78 |

- Of the 200 primary cells, 86 moved in opposite directions on the two metrics. We used Bonferroni adjustment for three statistics per comparison over 2,112 full comparisons and separately over 2,880 exclusion comparisons. This supported 55 of 58 joint gains and 52 of 56 joint losses.
- The previous 48 improved on average by 5.11% in absolute bias and 0.215% in RMSE. Against the earlier guard baseline on paired draws, joint losses fell from 48 to 37. The [transition table](../../results/robust48/followup/transitions.csv) shows 29 resolved, 19 retained and 18 new. Mean absolute bias rose by 1.38% in the other 152 cells and 6.80% in the two balanced compositions.
- Both streams and every deletion of one of ten shared blocks preserved the direction of the overall gains. The [jackknife](../../results/robust48/followup/uncertainty.csv) gave Monte Carlo standard errors of 0.00001400 and 0.00001692 pp for changes of −0.00021923 and −0.00015451 pp in absolute bias and RMSE. These estimates describe simulation noise conditional on the recorded chips.
- In the [ablation](../../results/robust48/followup/aggregate.csv), damping alone gave 0.050647 and 0.189044 pp for absolute bias and RMSE. Distribution correction alone gave 0.050509 and 0.188612 pp. Combining the two further reduced absolute bias while increasing RMSE relative to distribution correction alone.

## Matched refitting

All rows cover the same 56 cells. Single omission removes the evaluated composition in both windows. Double omission also removes middle20. The robust_refit and robust_double diagnostics change only the last slopes. **nested_refit and nested_double** also refit all 44 coefficients on the simulated compositions at those slopes. Rows labeled first evaluate the initial candidate on the follow-up draws, refitting it under the corresponding exclusions.

| Exclusion | Method | Absolute bias | RMSE |
|---|---|---:|---:|
| full | guard | 0.061257 | 0.204232 |
| full | natural | 0.063568 | 0.203461 |
| full | robust | 0.061954 | 0.203145 |
| full | first | 0.061137 | 0.203213 |
| refit | guard_refit | 0.061365 | 0.204262 |
| refit | natural_refit | 0.063679 | 0.203497 |
| refit | robust_refit | 0.062014 | 0.203162 |
| refit | nested_refit | 0.062031 | 0.203156 |
| refit | first_refit | 0.070696 | 0.205481 |
| double | guard_double | 0.061376 | 0.204253 |
| double | natural_double | 0.063691 | 0.203488 |
| double | robust_double | 0.062025 | 0.203165 |
| double | nested_double | 0.062044 | 0.203153 |
| double | first_double | 0.070002 | 0.205129 |

Under double omission, both errors decreased relative to natural_double. Absolute bias remained 1.09% above guard_double. The [mean of the per-cell RMS movements](../../results/robust48/followup/stability.csv) from the full prediction was 0.000774 pp for natural, 0.020219 for the initial attempt and 0.000513 for the revised fit. This is a 33.76% reduction relative to natural. Upstream models, features, training preferences and rare offsets remained fixed. The design used previous results and the first trial. Overlapping chips across compositions limit inference about unseen production lots.

## Coverage and cost by stop

We pooled counts across streams within each cell. The one-sided Wilson bounds use Bonferroni adjustment across 3,456 cells. The minima of observed coverage and of the adjusted bounds can come from different cells. Width is in pp.

| Panel | Stop | Cells | Minimum observed | Minimum adjusted bound | Width |
|---|---:|---:|---:|---:|---:|
| XMC | 24 | 888 | 95.996% | 95.860% | 0.30291 |
| XMC | 36 | 888 | 95.778% | 95.574% | 0.30803 |
| XMC | 48 | 888 | 95.803% | 95.404% | 0.30995 |
| AuthentiMem | 24 | 264 | 96.767% | 95.668% | 1.24500 |
| AuthentiMem | 36 | 264 | 97.733% | 96.780% | 1.19750 |
| AuthentiMem | 48 | 264 | 97.614% | 97.404% | 1.10000 |

The [2,664 XMC cells](../../results/robust48/followup/stops.csv) retain their previous results. The [792 external cells](../../results/robust48/followup/external_stops.csv) still show conservative coverage at 99.20% on average. Separately, across [168 double-omission cells](../../results/robust48/followup/double_stops.csv) the minimum observed coverage was 96.933% and the minimum adjusted lower bound was 96.072%.

In the first follow-up stream, thin_low in window 02–10 at 0.3 pp and 24 chips covered 2,894/3,000 draws (96.467%), with an adjusted lower bound of 94.766%. This was the only bound below 95%. We held the formula fixed and drew [two further samples of 20,000](../../results/robust48/followup/recheck.csv). Coverage was 97.070% and 96.955%, with adjusted bounds of 96.529% and 96.404%. Both errors remained higher than natural in this cell. These post hoc draws are separate from the main results.

Mean external width stayed at 1.18083 pp over stop-specific cells and 1.12099 pp at primary natural stops. Primary draws averaged 45.0812 boards and 306.2437 reads. Stop size indicates when the decision was made. For example, at the 0.2 pp target a stop at 24 still used a 36-board prefix. The union of reserved and reached boards never exceeded 48. Retaining the 288 [XMC cost rows per method](../../results/pool48/cost.csv) preserves the 30.49% cycle saving on XMC2015 and the 28.63% modeled cost saving on XMC2016 relative to fixed46.

## CLI and reproduction

Stored tables and live examples use the Python standard library.

```sh
python3 src/robust48.py
python3 src/robust48.py --group loss48
python3 src/robust48.py --group 24
python3 src/robust48.py --view history --group stop24 --target-rmse 0.5 --format csv
python3 src/robust48.py --view matched --cohort matched --group ordinary --phase replay
python3 src/robust48.py --view stability --scheme double --group ordinary
python3 src/robust48.py --view transitions --transition new
python3 src/robust48.py --view external_stops --method robust
python3 src/robust48.py --view stops
python3 src/robust48.py --view recheck --method robust
python3 src/robust48.py --view double_stops --method nested_double
python3 src/robust48.py --initial --view fold_summary --scheme double --change all
python3 src/robust48.py --cohort additional
python3 src/robust48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/robust48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
```

Recalculation requires the historical tables, the AuthentiMem source data, NumPy, SciPy and h5py. To omit the C++17 compiler for drawing samples, add `--portable` to the pilot, mixture and check commands.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
data=raw/authentimem/data.mat
python3.12 -B src/robust48_pilot.py --data "$data" --workers 5
python3.12 -B src/robust48_mixture.py --data "$data" --workers 5
python3.12 -B src/robust48_report.py --initial
python3.12 -B src/robust48_augmented.py --data "$data" --workers 5
python3.12 -B src/robust48_mixture.py --followup --data "$data" --workers 5
python3.12 -B src/robust48_report.py
python3.12 -B src/robust48_check.py --data "$data"
python3.12 -B -m unittest discover -s tests -p test_robust48.py
```
