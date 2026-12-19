# Bias and RMSE after reducing the correction

[Reports](README.md) · [Korean](../ko/joint48.md) · [Previous comparison](response48.md) · [First XMC plan](validation/JOINT48_PLAN.md) · [Confirmation](validation/JOINT48_SCALED.md) · [External plan](validation/JOINT48_EXTERNAL.md) · [Results](../../results/joint48/)

**All three XMC cases improved. On the same external assignments, joint losses fell from 24 to 13 against tilt_free in the fixed set of 25, and from 14 to 11 against partial in the fixed set of 15.** Across 176 complete XMC cells, mean absolute bias and RMSE fell 0.68% and 0.11%. Across 192 known external stop cells they fell 2.48% and 0.92%. With unchanged costs and widths under the 48-chip cap, all 3,024 pooled exact stop cells reached at least 95% observed coverage. These are new assignments on previously studied chips.

The target is the retained panel mean mismatch rate, averaging all 36 pairs of nine readings for each chip. Each cell reports absolute mean signed error and root mean squared error in percentage points (pp). We average cell metrics equally. Ordinary cells use observed stopping frequencies. Exact stop cells condition on the actual stopping count. Joint wins and losses require both metrics to move strictly in the same direction. Groups may overlap.

## Three XMC losses came mainly from variance

In the [historical comparison](../../results/joint48/historical.csv) of shift → response, adding u to the old error e changes MSE by Var(u) + 2 Cov(e,u) + the change in squared bias. The table uses millionths of a squared pp.

| Year / window | Target | Stop | Var(u) | 2 Cov(e,u) | Squared bias change | MSE change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2015 / 04 | 0.2 | 36 | 33.82 | −2.52 | +1.56 | +32.85 |
| 2015 / 11 | 0.4 | 48 | 68.39 | −52.98 | +0.05 | +15.46 |
| 2016 / 07 | 0.2 | ordinary | 44.52 | −25.81 | +2.24 | +20.95 |

The increment varied too much relative to the old errors it canceled. Variance accounted for 94.45% of the summed MSE increase. All three adjusted MSE difference intervals exclude zero. The absolute bias intervals include zero. The losses recurred in 10, 9 and 10 of ten training omissions respectively. In 2016/07, 59.11% reached 48. The weighted MSE contributions from 24, 36 and 48 were −15.54, −1.21 and +37.70 in the units above.

Using [half of the previous increment](../../results/joint48/half.csv) improved these three but worsened both metrics in 66 other cells. We [froze a new increment](https://github.com/Kowntaewook/sram-puf-cli/commit/5fa5505d3d2e66ab797e9a9ce6e1424afc23ad26) that uses the size of the last change relative to the interval half-width and its interactions. The [fit](../../src/joint48_fit.py) used 2,800 historical pilot assignments per cell with reuse in rare cells. It penalizes variance growth, regressions on earlier groups and training gaps. Both years informed development. Only the two base candidates refit during omission tests. Of 133 terms, 132 survived rounding. The new increment is capped at 15% of the half-width before scaling.

The [first run](../../results/joint48/summary.csv) improved all three and all 30 omission cases. Across 176 complete cells, absolute bias went from 0.014610 to 0.014360 pp and RMSE from 0.050697 to 0.050648 pp. There were 79 joint wins and six joint losses. Mean RMSE rose slightly for loss8 and loss11.

We used paired moments to [screen weights](../../results/joint48/scaling.csv) on this new increment. Weights 0.25, 0.40, 0.50, 0.60, 0.75 and 1.00 gave 0, 0, 1, 2, 4 and 6 joint losses. We [fixed 0.40](https://github.com/Kowntaewook/sram-puf-cli/commit/bdf98a828bfbc233caab19133ed8d2f6699dfca2), the larger weight with no losses in this screen, then confirmed on two different random streams. The following estimates use the confirmation streams only.

### XMC confirmation for response → joint at 40%

| Group | Cells | Absolute bias | RMSE | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: |
| loss3 | 3 | 0.035757 → 0.035475 | 0.061897 → 0.061733 | 3 / 0 |
| loss3 × 10 | 30 | 0.035232 → 0.034950 | 0.061644 → 0.061479 | 30 / 0 |
| loss6 | 6 | 0.003117 → 0.003203 | 0.046174 → 0.046152 | 0 / 0 |
| loss2 | 2 | 0.000590 → 0.000563 | 0.055826 → 0.055733 | 1 / 0 |
| prior95 | 95 | 0.018300 → 0.018132 | 0.052714 → 0.052630 | 76 / 0 |
| loss8 | 8 | 0.010260 → 0.010118 | 0.050457 → 0.050414 | 4 / 0 |
| loss11 | 11 | 0.006446 → 0.006393 | 0.048308 → 0.048287 | 9 / 0 |
| loss2015 | 4 | 0.036012 → 0.035873 | 0.060303 → 0.060252 | 4 / 0 |
| loss2016 | 4 | 0.002408 → 0.002387 | 0.044766 → 0.044721 | 3 / 0 |
| prior104 | 104 | 0.014435 → 0.014338 | 0.050179 → 0.050138 | 61 / 0 |
| complete | 176 | 0.014588 → 0.014488 | 0.050695 → 0.050638 | 97 / 0 |
| deletion | 1760 | 0.015433 → 0.015331 | 0.051041 → 0.050981 | 1011 / 44 |
| holdout | 8 | 0.032725 → 0.032725 | 0.066575 → 0.066574 | 2 / 0 |
| supplement | 1872 | 0.021914 → 0.021733 | 0.056089 → 0.056010 | 1068 / 200 |

Both streams had zero joint losses in the [176 complete cells](../../results/joint48/scaled/summary.csv), with 97 and 96 joint wins. In pooled results 97 improved both metrics, 42 increased absolute bias alone and 37 increased RMSE alone. The [paired adjusted intervals](../../results/joint48/scaled/diagnosis.csv) support both gains in 92 cases, including the three targeted cells. Variance fell for the two 2015 cases. In 2016/07 the fall in squared bias outweighed a small rise in variance. Against shift, all 95 prior gains persisted.

All six initial losses now have lower RMSE but higher absolute bias. The largest bias increase, 0.000457 pp, occurred in 2016/11 at 0.4 and 48 chips. The 40% correction kept both averages lower on the earlier loss2, loss8 and loss11 groups. [Maximum RMSE gaps](../../results/joint48/scaled/gaps.csv) fell from 0.004416 to 0.004370 pp for 2015 training and 0.006003 to 0.005914 pp for 2016. The zero joint losses apply only to complete cells. There were 44 in deletion and 200 in supplement.

## Two disjoint sets of external losses

We fixed the [cell identities](../../results/joint48/external_history.csv) from the last comparison on the eight known AuthentiMem compositions. Each has two recording windows, four targets and three stopping counts. The 25 and 15 sets are disjoint.

| Set | Comparison | Negative biases | Absolute bias | RMSE | Repeated in both streams |
| --- | --- | ---: | ---: | ---: | ---: |
| loss25 | tilt_free → stable | 20/25 | 0.092607 → 0.100881 | 0.226036 → 0.236754 | 24/25 |
| loss15 | partial → stable | 2/15 | 0.052214 → 0.091535 | 0.208937 → 0.238961 | 12/15 |

- Among loss25, 21 were among the previous 111 gains. Variance rose in 18. At target 0.5, variance contributed 96.1% of the MSE increase across 11 cells. All ten losses at 0.2 or 0.3 underestimated the mean after removing low scores. At target 0.3, the increase in squared bias outweighed the fall in variance.
- The loss15 group is the subset of the historical 19 still worse than partial. All were early stops, 13 overestimated the mean, and six cells at 0.2 and 36 chips contributed 82.2% of the MSE increase. A uniform downward correction would amplify underestimation in the other set. The two remaining losses against partial occurred in mixed20 at 0.5 and 24 chips and low20 at 0.5 and 48 chips, giving 17 in total.

The [frozen external rule](https://github.com/Kowntaewook/sram-puf-cli/commit/a702406653155198419f1e8c901c63e52eddb3d2) adds a residual to stable. It uses the observed score distribution, spread, mean after the first 24 observations when available, earlier point estimates and plan interactions. The [261-term fit](../../src/joint48_pilot.py) recomputes three comparators on the same historical pilot draws. Penalties cover target 0.5 variance, both historical loss groups, previous gains and ordinary errors. We explored feature sets and penalty weights on eight known compositions. Each window and composition used 16,000 ordinary pilot draws plus 1,600 per rare cell.

The estimate reads no manufacturer, chip ID, frame size or historical fractions. Fitted weights retain information from historical panels. Frame size sets the interval radius. The estimate can leave the observed sample range, with a final bound of 0–100%. The simple control uses tilt_free at 0.5, response at 0.2 and 36 chips, and stable elsewhere.

### Paired external results for stable → joint

We used two new streams, each with 50,000 ordinary draws per composition and recording window, plus 3,000 conditional draws for each of five rare cells. The known, held and new groups contain 8, 3 and 2 compositions already examined in prior work. Only known entered the fit. The unseen group uses two first-time removal patterns. From scores below 1%, from 1% to below 3%, and from 6% to below 9%, we removed 5, 10, 5 chips or 8, 4, 8. We used the same removals in both windows and retained 325 chips each time.

| Group | Cells | Absolute bias | RMSE | Joint wins / losses |
| --- | ---: | ---: | ---: | ---: |
| known / loss25 | 25 | 0.100703 → 0.096852 | 0.236511 → 0.232407 | 13 / 1 |
| known / loss15 | 15 | 0.091935 → 0.077128 | 0.239192 → 0.228140 | 6 / 0 |
| known / loss17 | 17 | 0.088424 → 0.075648 | 0.242228 → 0.231617 | 7 / 0 |
| known / loss19 | 19 | 0.083544 → 0.071601 | 0.236442 → 0.227754 | 6 / 0 |
| known / prior75 | 75 | 0.077027 → 0.072841 | 0.224758 → 0.222378 | 17 / 3 |
| known / prior111 | 111 | 0.080971 → 0.080490 | 0.230068 → 0.229171 | 29 / 10 |
| known / ordinary | 64 | 0.065112 → 0.064100 | 0.204959 → 0.203949 | 22 / 5 |
| known / stops | 192 | 0.074732 → 0.072880 | 0.226502 → 0.224429 | 53 / 13 |
| known / 24 | 64 | 0.078910 → 0.078643 | 0.248716 → 0.246525 | 20 / 4 |
| known / 36 | 64 | 0.083111 → 0.078735 | 0.232931 → 0.230348 | 12 / 5 |
| known / 48 | 64 | 0.062175 → 0.061263 | 0.197860 → 0.196415 | 21 / 4 |
| held / ordinary | 24 | 0.035434 → 0.034991 | 0.189623 → 0.188874 | 6 / 4 |
| held / stops | 72 | 0.042178 → 0.042296 | 0.212298 → 0.211730 | 17 / 11 |
| new / ordinary | 16 | 0.081264 → 0.079481 | 0.195107 → 0.192999 | 11 / 0 |
| new / stops | 48 | 0.066915 → 0.062367 | 0.221267 → 0.215913 | 23 / 5 |
| unseen / ordinary | 16 | 0.039245 → 0.037765 | 0.187958 → 0.186384 | 7 / 2 |
| unseen / stops | 48 | 0.037764 → 0.036388 | 0.212570 → 0.210648 | 16 / 7 |

The previous losses define fixed keys. The [same-draw comparison](../../results/joint48/aggregate.csv) measures how many of those losses recur under each formula. A lower count also includes cases where only one metric improved.

| Fixed group | Reference | Losses with stable | Losses with joint | Wins with joint | Mixed with joint |
| --- | --- | ---: | ---: | ---: | ---: |
| loss25 | tilt_free | 24 | 13 | 3 | 9 |
| loss15 | partial | 14 | 11 | 2 | 2 |
| loss19 | partial | 15 | 12 | 2 | 5 |
| known / 192 | tilt_free | 25 | 21 | 68 | 103 |
| known / 192 | partial | 18 | 14 | 128 | 50 |

Against stable, mean absolute bias and RMSE fell 3.82% and 1.74% in loss25, and 16.11% and 4.62% in loss15. Of all 13 [joint regressions](../../results/joint48/external_diagnosis.csv) across 192 known cells, one came from the two target groups (low20, readings 2–10, 0.2, stop 36). Six occurred in thin_high. All 19 earlier gains over tilt_free persisted. The two streams separately left 13 and 13 losses against tilt_free in loss25 and 10 and 12 against partial in loss15.

Across known cells simple gave the lowest RMSE at 0.221150 pp but increased absolute bias to 0.075804 pp and worsened both thin_low averages. Joint lowered both averages at each stop. In [thin_low and upper20](../../results/joint48/external_summary.csv) the reductions were respectively 0.58% and 0.24%, and 0.37% and 0.58%. Ordinary RMSE rose 0.55% for thin_low. In held, mean absolute bias rose 0.28% at equal stop weights. In the two unseen mixtures both metrics fell on average, but seven of 48 cells worsened together. These external changes are descriptive. Individual error differences were not tested for statistical significance.

## Coverage and measurement costs

Each stop covers 888 [XMC confirmation cells](../../results/joint48/scaled/stops.csv) and 120 [external cells](../../results/joint48/external.csv). The table shows the minimum observed coverage at each stop. Invalid intervals count as misses. The one-sided Wilson bounds adjust within the existing XMC families and within each set of 24 external cells per composition.

| Panel | 24 chips | 36 chips | 48 chips | Lowest adjusted bound |
| --- | ---: | ---: | ---: | ---: |
| XMC | 97.69% | 97.49% | 97.65% | 97.28% |
| AuthentiMem | 99.65% | 99.37% | 99.44% | 99.26% |

All paired schedules and widths were unchanged. Mean widths were 0.331005 pp in complete XMC and 1.572993 pp over known external stops. Coverage remains conservative. The results do not establish a guarantee for other chips or manufacturers.

Using [180,000 ordinary cost trials per XMC panel](../../results/joint48/scaled/budget.csv), mean devices were 32.38 and 33.16. Against fixed46, 2015 power cycles fell from 3,235.89 to 2,248.33 (30.52%) and modeled 2016 cost fell from KRW 1,906,186 to 1,361,997 (28.55%). Known external compositions averaged 44.90 devices and 305.71 readings. Reservations can exceed the stop. The cap stayed at 48. There was no incremental measurement cost relative to the previous estimators.

## CLI and reproduction

The standard-library CLI reads stored tables and scores a recorded schedule. Use `--scaled` for the XMC confirmation or omit it for the first fit. Choose scope and estimator before sampling. External losses in the aggregate table compare against stable by default. The vs_tilt_losses and vs_partial_losses fields use the older references.

```sh
python3 src/joint48.py --view historical --family complete --group loss3
python3 src/joint48.py --group loss3
python3 src/joint48.py --view scaling --group total
python3 src/joint48.py --scaled --group loss3
python3 src/joint48.py --scaled --group loss6
python3 src/joint48.py --scaled --view diagnosis --group loss3
python3 src/joint48.py --scaled --view gaps
python3 src/joint48.py --scaled --view budget
python3 src/joint48.py --scaled --view stops --method joint
python3 src/joint48.py --view external_history --group loss25
python3 src/joint48.py --view external_history --group loss15
python3 src/joint48.py --view aggregate --cohort known --method joint
python3 src/joint48.py --view aggregate --group loss25
python3 src/joint48.py --view aggregate --group loss15
python3 src/joint48.py --view aggregate --group stops --cohort unseen
python3 src/joint48.py --view external_diagnosis --reference partial --group loss15
python3 src/joint48.py --view external_summary --change upper20 --group stops
python3 src/joint48.py --schedule --total 143 --target-rmse 0.5 --seed 123
python3 src/joint48.py --input examples/center48.json --scope xmc --source XMC2016 --total 143 --target-rmse 0.5 --stop 24 --scaled
python3 src/joint48.py --input examples/center48.json --scope external --estimator joint --total 143 --target-rmse 0.5 --stop 24
```

Full reproduction needs the [dependencies](../../requirements.txt), a C++17 compiler and the original [data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download) in `raw/authentimem/`. The reader checks its checksum.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/joint48_fit.py
python3.12 -B src/joint48_study.py --workers 4
python3.12 -B src/joint48_study.py --workers 4 --scaled
python3.12 -B src/joint48_pilot.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/joint48_mixture.py --data raw/authentimem/data.mat --workers 6
python3.12 -B src/joint48_report.py
python3.12 -B -m unittest discover -s tests -p test_joint48.py
```
