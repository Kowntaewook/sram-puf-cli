# Narrower intervals and external estimation errors

[Reports](README.md) · [Korean](../ko/taper48.md) · [Frozen groups](validation/TAPER48_PLAN.md) · [External plan](validation/TAPER48_EXTERNAL.md) · [Results](../../results/taper48/)

**The 48-chip schedule covered the reference mean in at least 95% of assignments in each of 3,072 pooled stop cells.** XMC intervals narrowed 6.00% at the same point estimate. Across 408 AuthentiMem cells, interval width fell 20.74%, mean absolute bias 1.21% and mean RMSE 0.69% against joint. Both errors fell in 21 of 31 previously flagged cases and rose together in none of those 31. Across the full external comparison they rose together in 47 cells. The same chips were reassigned.

## What happened to the 31 flagged cases

The first two error columns show relative changes against joint. The last column counts losses to the older reference, reassessing both joint and taper on identical new draws. The previous counts of 13 and 7 did not fully replicate.

| Group | Abs. bias | RMSE | Both improved | Both worse | Earlier reference | Losses, joint → taper |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| loss13 | −3.27% | −1.32% | 8 | 0 | stable | 12 → 4 |
| loss7 | −5.18% | −2.31% | 6 | 0 | stable | 5 → 0 |
| loss11 | −5.00% | −1.61% | 7 | 0 | partial | 11 → 8 |

In [paired replays](../../results/taper48/pairs.csv), simultaneous Monte Carlo intervals supported both improvements against joint in 7, 4 and 5 cases respectively. The other ten of the 31 had mixed directions. Against the older references, only 1, 1 and 0 cases beat both metrics. The two streams separately left 5 and 4 losses to stable in loss13, 1 and 0 in loss7, and 9 and 7 to partial in loss11.

For each comparison we formed normal-approximation intervals for the mean difference, mean sum and mean difference of squared errors. A decrease in absolute bias requires matching signs for the first two. A decrease in RMSE requires the third to be positive. We adjusted the two-sided 5% error allowance over three quantities and 62 evaluation comparisons. The analogous 31 historical comparisons are descriptive because they were selected on the same results. These intervals quantify reassignment noise only.

Of the [12 remaining losses](../../results/taper48/diagnosis.csv), eight stopped at 36 and four at 24. The paired intervals supported all four losses to stable and six of the eight losses to partial. In loss7, no case still lost both metrics to stable, but six of seven showed mixed directions.

## Why the two errors rose

The [historical comparison](../../results/taper48/history.csv) fixes three disjoint groups from [the previous experiment](joint48.md). A loss requires **both** absolute bias and RMSE to increase. A tie or an improvement on one metric alone does not count as a win. For a reference error e and a change u, the MSE increase equals Var(u) + 2 Cov(e,u) plus the change in squared bias. The variance share divides the sum of the first two terms by the sum of MSE changes within each group.

| Group | Reference | Cases | Positive bias | Variance increased | Variance share | Both streams reproduced |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| loss13 | stable | 13 | 8 | 9 | 65.27% | 12 |
| loss7 | stable | 7 | 0 | 7 | 95.27% | 7 |
| loss11 | partial | 11 | 10 | 9 | 70.20% | 10 |

- Six losses among the original eight compositions were in thin_high. Removing half the chips with scores of at least 9% lowered the target, and joint overestimated in all six. The other seven losses had mixed signs. A common downward shift would push five of them farther from the target.
- Both previously unseen compositions had negative bias in all seven losses. Four cases at target 0.4 and stop 36 accounted for 66.65% of their excess MSE. Across all 30 previous composition-window combinations, variance rose in 27 at 0.4/36 and 26 at 0.3/24. The rollback control restores stable at just those two stops.
- The 11 cases are the subset of the earlier loss15 still losing to partial. All stopped early. Four first-window cases at 0.2/36 accounted for 74.96% of their excess MSE. The partial control uses historical band proportions. Its point and interval midpoint can differ.

## What changed

The [XMC plan](validation/TAPER48_PLAN.md) keeps the 40% increment and multiplies only the final half-width by 0.94. The [external plan](validation/TAPER48_EXTERNAL.md) retains the measurement schedule. A separate correction at each target and stop uses observed score fractions, dispersion, upper-tail values and differences between the reserved nine-record score and its reached triple. It does not use manufacturer, removed-chip identities, population proportions or the reference mean as prediction inputs.

The [pilot](../../src/taper48_pilot.py) used 22,000 ordinary draws per window and composition plus 2,000 per rare cell. Two penalized fits use 90 terms per cell, with different weights on prior gains and regressions. The first also penalizes variance increases at 0.4/36 and 0.3/24. We selected the features and penalties after exploratory comparisons on these same development draws. We weighted the fits 70/30 and retained 80% of their combined increment to temper the effect of fitting many coefficients.

The old half-width included a fixed 0.27 point allowance even where the new center had much smaller errors. The worst previous cell at each stop was in upper20. All 77, 331 and 556 misses respectively had intervals entirely above the truth. We kept two-sided intervals to allow for errors of the opposite sign. On separate draws (44,000 ordinary and 4,000 per rare cell), we took the largest 97.5th percentile of absolute error over 16 development frames per target and stop, rounded up to 0.01 points. The [12 frozen half-widths](../../results/taper48/parameters.csv) range from 0.57 to 0.70 points. The worst-frame rule leaves some overcoverage.

The [XMC rule](https://github.com/Kowntaewook/sram-puf-cli/commit/1ee7db61b6af2922b1dc7f9f3783b94f1a7fc7df) and [external rule](https://github.com/Kowntaewook/sram-puf-cli/commit/ffe1840741a8a564fc6f596440c38a08c5a86714) were fixed before their respective evaluations. The two external streams each use 50,000 ordinary draws per composition and window and 3,000 separate draws per rare cell. All methods see the same assignments within a comparison. The external panels use records 2–10 and 11–19. The target is the mean of the remaining chips’ 36-pair mismatch scores. We average the absolute value of each cell's signed mean error and each cell's RMSE, in percentage points. Ordinary estimates follow the actual stopping frequencies. Group averages weight cells equally.

The [decomposition](../../results/taper48/pairs.csv) also distinguishes extra variation from a poor direction. In loss7 the variance of the old adjustment added 0.00526 and twice its covariance added 0.00771 squared points in total. In loss11 the variance term was 0.37253 and covariance offset 0.25906. After the update, the covariance with the joint error outweighed the new increment variance in all three groups in aggregate.

## External comparison

Each arrow compares joint with taper on the same draws. The last column counts cases where both errors fell or both rose relative to joint. Known was used for development. The held, new and unseen sets had been inspected in earlier experiments. Only challenge introduces previously unevaluated removal plans. These remove 12/6/2 and 2/6/12 chips from the low, middle and upper bands in both windows.

| Set | Cells | Abs. bias (pp) | RMSE (pp) | Better / worse |
| --- | ---: | ---: | ---: | ---: |
| loss13 | 13 | 0.055550 → 0.053736 | 0.199708 → 0.197071 | 8 / 0 |
| loss7 | 7 | 0.040773 → 0.038663 | 0.195524 → 0.191012 | 6 / 0 |
| loss11 | 11 | 0.082183 → 0.078070 | 0.238181 → 0.234339 | 7 / 0 |
| loss25 | 25 | 0.097185 → 0.097471 | 0.232602 → 0.231579 | 8 / 3 |
| loss15 | 15 | 0.078387 → 0.076345 | 0.228882 → 0.226051 | 8 / 1 |
| loss19 | 19 | 0.072169 → 0.069872 | 0.228715 → 0.226132 | 9 / 1 |
| known / 24 | 64 | 0.078848 → 0.078652 | 0.246843 → 0.244964 | 18 / 4 |
| known / 36 | 64 | 0.079078 → 0.077993 | 0.230608 → 0.229656 | 22 / 6 |
| known / 48 | 64 | 0.061394 → 0.061009 | 0.196318 → 0.195425 | 26 / 0 |
| known | 192 | 0.073106 → 0.072551 | 0.224590 → 0.223349 | 66 / 10 |
| held | 72 | 0.041608 → 0.041453 | 0.211334 → 0.209641 | 17 / 10 |
| new | 48 | 0.062329 → 0.060630 | 0.215874 → 0.214148 | 23 / 5 |
| unseen | 48 | 0.036630 → 0.035133 | 0.210739 → 0.208756 | 26 / 11 |
| challenge | 48 | 0.046072 → 0.045658 | 0.213622 → 0.211941 | 11 / 11 |
| known ordinary | 64 | 0.064368 → 0.063667 | 0.203946 → 0.203573 | 25 / 2 |
| held ordinary | 24 | 0.034293 → 0.034545 | 0.187750 → 0.187676 | 4 / 7 |
| new ordinary | 16 | 0.079095 → 0.077704 | 0.193108 → 0.192728 | 8 / 0 |
| unseen ordinary | 16 | 0.037586 → 0.037277 | 0.186336 → 0.186099 | 5 / 3 |
| challenge ordinary | 16 | 0.049355 → 0.049840 | 0.193339 → 0.193268 | 1 / 7 |

Across all 408 exact stops, the averages fell from 0.058808 to 0.058095 points and from 0.218305 to 0.216788 points. Both improved in 143 cells and both worsened in 47. The 19 earlier gains against tilt_free all held. Across the 192 known cells, losses to stable fell from 16 to 15, and losses to partial fell from 16 to 11. The earlier loss25 had 0.29% higher mean absolute bias. The [composition breakdown](../../results/taper48/compositions.csv) shows lower RMSE in all 17 compositions, with higher absolute bias in thin_low (+0.32%), low20 (+0.62%), upper20 (+0.91%) and low5_upper15 (+1.62%). For challenge the equal-stop means improved, but ordinary absolute bias rose 0.98%.

### Separate effects of the point and width on 192 known cells

| Method | Abs. bias | RMSE | Width | Mean coverage | Minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| partial | 0.107760 | 0.271538 | 1.572993 | 99.618% | 96.417% |
| tilt_free | 0.078469 | 0.228760 | 1.572993 | 99.886% | 99.131% |
| stable | 0.074981 | 0.226671 | 1.572993 | 99.897% | 99.203% |
| joint | 0.073106 | 0.224590 | 1.572993 | 99.905% | 99.346% |
| rollback | 0.073435 | 0.223876 | 1.572993 | 99.907% | 99.346% |
| width_only | 0.073106 | 0.224590 | 1.246667 | 99.213% | 97.102% |
| point_only | 0.072551 | 0.223349 | 1.572993 | 99.906% | 99.337% |
| taper | 0.072551 | 0.223349 | 1.246667 | 99.238% | 97.376% |

The rollback lowers RMSE but increases bias. Changing only the point barely affects overcoverage. Narrower intervals account for the reduction. At the tighter width the new point raises minimum coverage from 97.10% to 97.38%.

## Coverage and cost

| Panel | Stop | Cells | Mean width (pp) | Mean coverage (%) | Minimum (%) | Adjusted lower (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| XMC | 24 | 888 | 0.3305 → 0.3107 | 99.506 → 99.238 | 96.577 | 96.451 |
| XMC | 36 | 888 | 0.3361 → 0.3159 | 99.547 → 99.297 | 96.298 | 96.107 |
| XMC | 48 | 888 | 0.3382 → 0.3179 | 99.512 → 99.253 | 96.416 | 96.018 |
| XMC | All | 2664 | 0.3349 → 0.3148 | 99.522 → 99.263 | 96.298 | 96.018 |
| AuthentiMem | 24 | 136 | 1.6135 → 1.3150 | 99.976 → 99.662 | 97.533 | 96.555 |
| AuthentiMem | 36 | 136 | 1.5876 → 1.2650 | 99.932 → 99.530 | 97.612 | 96.690 |
| AuthentiMem | 48 | 136 | 1.5175 → 1.1600 | 99.864 → 99.079 | 97.376 | 96.988 |
| AuthentiMem | All | 408 | 1.5729 → 1.2467 | 99.924 → 99.423 | 97.376 | 96.555 |

The [XMC](../../results/taper48/stops.csv) and [external](../../results/taper48/external_stops.csv) tables report one-sided Wilson lower bounds with a Bonferroni correction over all 3,072 stops for the new method (global_low_pct). No invalid intervals occurred. Each stream separately exceeded 95%, with minima 96.27% and 96.32% on XMC and 97.31% and 97.30% externally. Mean coverage remains above 99%. After narrowing, all three external minima were in thin_low. In upper20, the worst cell at each stop still missed only on the high side.

The [XMC estimate](../../results/taper48/summary.csv) is identical to joint for every draw. Against the older response method, all three previously flagged cases still improved. The complete set now has one joint regression in 176 cells at XMC2016 window 08, target 0.2, stop 48, shared by joint and taper. The differences are 0.0000084 and 0.0000021 points.

The [XMC invoices](../../results/taper48/budget.csv) match joint exactly. Relative to fixed46 on the same new draws, XMC2015 used 30.35% fewer power cycles and XMC2016 modeled cost fell 28.63%. The mean chip counts were 32.45 and 33.12. External ordinary draws used 45.05 chips and 306.14 reads on average. The reserved prefix may exceed the stopping count. The union never exceeded 48 chips. These repeated assignments cannot establish coverage on new hardware.

## Run the CLI

Use the standard library from the repository root. Choose the scope and, for XMC, source year before measurement. The example file demonstrates input format only.

```sh
python3 src/taper48.py --view history --group loss13
python3 src/taper48.py --view history --group loss7
python3 src/taper48.py --view history --group loss11
python3 src/taper48.py --view pairs --group loss11 --reference partial --format csv
python3 src/taper48.py --view diagnosis --group loss7 --reference joint
python3 src/taper48.py --view aggregate --group loss13
python3 src/taper48.py --view aggregate --group loss7
python3 src/taper48.py --view aggregate --group loss11
python3 src/taper48.py --view aggregate --cohort challenge
python3 src/taper48.py --view compositions --change thin_high
python3 src/taper48.py --view external_stops --method taper
python3 src/taper48.py --view stops --method taper
python3 src/taper48.py --view summary --group loss3
python3 src/taper48.py --view budget
python3 src/taper48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/taper48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
python3 src/taper48.py --input examples/center48.json --scope xmc --source XMC2016 --total 143 --target-rmse 0.5 --stop 24
```

Full regeneration requires [dependencies](../../requirements.txt), a C++17 compiler and the local [AuthentiMem data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download). The pilot command checks the fitted coefficients and widths against the frozen table. Numerical libraries may change individual fitted coefficients. Use the frozen table for the reported replay.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/taper48_study.py --workers 4
python3.12 -B src/taper48_pilot.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/taper48_mixture.py --data raw/authentimem/data.mat --workers 6
python3.12 -B src/taper48_pairs.py --data raw/authentimem/data.mat --workers 2
python3.12 -B src/taper48_report.py
python3.12 -B -m unittest discover -s tests -p test_taper48.py
```
