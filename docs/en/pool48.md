# How much depends on middle20?

[Korean edition](../ko/pool48.md) · [Plan](validation/POOL48_PLAN.md) · [First rule](validation/POOL48_POLICY.md) · [Follow-up](validation/POOL48_GUARD.md) · [CLI](../../src/pool48.py) · [Results](../../results/pool48/)

**Removing middle20 from both fitting and evaluation still left a gain over shrink.** Across 168 matched conditions, mean absolute bias fell 0.83% and mean RMSE fell 0.27%. Across 600 external exact stops the reductions were 0.89% and 0.49%. At natural stopping, bias rose 0.76%. Keep the new estimate experimental.

## Where the previous errors came from

The [historical audit](../../results/pool48/history.csv) fixes all labels using the [preceding experiment](shrink48.md). The two measures are the absolute value of the mean signed error and the root mean squared error, in percentage points (pp). Both refer to the mean mismatch rate of the recorded chips in that particular window and composition.

- Of 552 cells, 158 lost to select on both measures. Of those, 157 already lost after the fixed part of shrink, 148 repeated on both streams and 114 had simultaneous Monte Carlo support. Summed MSE increased by 0.156305 pp². Squared bias contributed +0.160215 and variance −0.003910. The fitted slopes offset 0.044714 of the MSE increase from the fixed part.
- All 26 losses at 24 chips and targets of 0.2 or 0.3 pp had negative final bias. All remaining 132 had positive bias. In the former, subtracting 0.010 pp from margin could deepen underestimation. At 36 chips and targets of 0.3 or 0.4 pp the opposite shift could amplify overestimation.
- At 0.2 pp and 36 chips, 32 of the 33 outside the original nine already had positive bias under select. Absolute bias moved from 0.068464 to 0.074907 after the fixed part and to 0.075087 after the fitted terms. The fixed part accounted for 97.28% of the 9.67% increase. Variance fell in 32 cells. Eight of these 33 overlap the 158. Removing the two middle20 windows from the summary raised the historical increase to 13.79% over the remaining 31.

## Two comparisons

[The plan](../../validation/POOL48_PLAN.md) fixed the groups at `560d8cf`. In the first rule, `pool`, observed fractions and the score mean modify the old anchor. At 48 chips the direct middle fraction coefficient changes from −0.35 to −0.21. The [three residual slopes](../../src/pool48_pilot.py) penalize average movements within pilot frames. No chip identities, composition labels, future scores or reference means enter live prediction.

We froze the first rule at `1b4ce7b`. In the [first replay](../../results/pool48/aggregate.csv) both external means improved, but 48-chip absolute bias rose from 0.051032 to 0.051477 and RMSE from 0.183042 to 0.184592. Natural estimates also deteriorated. The late stop dominates natural measurements at tight targets. We retained those results at `3341504`.

The [follow-up](../../src/pool48_external.py) called `guard` blends the two estimates and adds a linear adjustment based on the observed taper estimate. At 48 it keeps 20% of shrink and 80% of pool before the linear adjustment. We fixed the rule at `902ed72` before scoring two more streams. This second analysis is exploratory. Its configuration reflects the first results.

## Follow-up on common assignments

[Equal-weight means](../../results/pool48/guard_aggregate.csv) compare **shrink → guard** on the second replay. A cell combines composition, window, target and exact stop. Natural rows use actual stop frequencies before calculating errors. Groups overlap. The last column counts joint gains and joint losses. The rest have mixed results or ties.

| Group | Cells | Absolute bias | RMSE | Both down / up |
|---|---:|---:|---:|---:|
| Historical losses | 158 | 0.057815 → 0.056345 | 0.208652 → 0.207431 | 82 / 26 |
| Remaining cells | 394 | 0.049080 → 0.048885 | 0.212426 → 0.211413 | 174 / 103 |
| Original nine at 36 | 9 | 0.085163 → 0.093762 | 0.212855 → 0.212859 | 0 / 3 |
| Other 33 at 36 | 33 | 0.076185 → 0.066136 | 0.215603 → 0.211475 | 27 / 2 |
| Other 33 without middle20 | 31 | 0.076375 → 0.067521 | 0.220323 → 0.216647 | 25 / 2 |
| First 408 | 408 | 0.056086 → 0.055612 | 0.213253 → 0.212255 | 186 / 104 |
| Earlier 504 | 504 | 0.051826 → 0.051246 | 0.211659 → 0.210625 | 231 / 120 |
| All prior cells | 552 | 0.051580 → 0.051020 | 0.211345 → 0.210273 | 256 / 129 |
| Two additional mixtures | 48 | 0.072806 → 0.073313 | 0.216527 → 0.215909 | 19 / 17 |
| All exact stops | 600 | 0.053278 → 0.052804 | 0.211760 → 0.210724 | 275 / 146 |
| All except middle20 | 576 | 0.053215 → 0.052739 | 0.212426 → 0.211430 | 264 / 137 |
| Outside eight pilot mixtures | 408 | 0.044717 → 0.044288 | 0.207851 → 0.206687 | 187 / 87 |
| Stop at 24 | 200 | 0.051478 → 0.051376 | 0.234355 → 0.233514 | 78 / 58 |
| Stop at 36 | 200 | 0.057306 → 0.055474 | 0.217927 → 0.216620 | 109 / 43 |
| Stop at 48 | 200 | 0.051051 → 0.051561 | 0.182998 → 0.182038 | 88 / 45 |
| Natural stops | 200 | 0.051517 → 0.051910 | 0.191211 → 0.190397 | 84 / 35 |

The 158 still trail select on average (0.048685 and 0.206204 for select). Of these, 96 still lost both comparisons to select. In the other 33, guard improved both means even against select (0.069129 and 0.219920). Within the original nine, both errors rose versus shrink on both windows of thin_low and the first window of low20. The mean RMSE change there was only +0.000004 pp. Compared with select, guard won both measures in six of nine and lost both in none.

Against shrink, [paired simultaneous intervals](../../results/pool48/guard_pairs.csv) supported 221 joint wins and 114 joint losses among 600 cells, 60 and 23 among the 158 and 25 and zero among the 33. They use the difference and sum of paired errors and the difference of squared errors, with a normal approximation and Bonferroni adjustment over three contrasts for each of 2,400 comparisons. Refits use a separate 720-comparison family. These checks address allocation noise. Overlapping chips and windows prevent interpreting the cells as independent devices or the counts as a test of a population-average effect.

Over all 600, pool on the same draws averaged 0.052963 and 0.210660 pp. Guard reduced absolute bias further at a small RMSE cost versus pool. Natural RMSE improved from 0.192573 with pool to 0.190397 with guard. In the two evaluation streams separately, guard reduced equal-cell absolute bias by 0.91% and 0.81% versus shrink. Natural bias rose in both.

The [cell-level audit](../../results/pool48/guard_diagnosis.csv) splits 146 joint losses to shrink into 26 from the 158, 103 from the other 394 and 17 from the two additional mixtures. The most frequent were 0.2 pp at 24 and 0.4 pp at 36, with 28 each.

## Rare stop precision check

None of 5,000,000 ordinary assignments at 0.2 pp reached 36 chips. Each window and composition used two batches of 50,000 ordinary assignments and two independent batches of 3,000 conditional assignments for each of five rare cells. Conditional assignments never contribute to natural estimates or cost.

We fixed a [separate repeat](../../src/pool48_repeat.py) at `81529f5` with 18,000 new conditional assignments per historical cell, 756,000 in total. [The repeat](../../results/pool48/repeat.csv) gave 0.076400 → 0.066344 pp absolute bias and 0.216331 → 0.212268 pp RMSE for the 33 versus shrink. Both errors fell in 26 and rose in one. Among the original nine, absolute bias rose from 0.086646 to 0.095423 and RMSE from 0.213296 to 0.213416. The same three joint losses repeated and all three had simultaneous support. In the other 33, 25 gains and no losses had support under the separate 84-comparison adjustment. Minimum observed coverage was 97.76%. We kept the repeat separate from both main streams.

## What removing middle20 changes

Here middle20 means removing 20 chips in the 1% to under 3% score band. In the [old refits](../../results/shrink48/fold_summary.csv), this composition contributed 0.428665 pp of summed absolute bias reduction against select, exceeding the total 0.330230 pp over all 192. Omitting it from the summary reversed the gain (0.073459 → 0.074045).

The [new refits](../../results/pool48/guard_fold_summary.csv) first exclude the evaluated composition from both windows of both pilot batches. The second group drops middle20 only from the summary. The last group also removes it from training, leaving six compositions per fit. Each control uses the same omissions and assignment indices. Only the last stage is refitted. Earlier models, design choices and calibration constants have seen these panels.

| Exclusions | Cells | Method | Absolute bias | RMSE |
|---|---:|---|---:|---:|
| Hold out evaluated mixture | 192 | select | 0.073367 | 0.222333 |
| Hold out evaluated mixture | 192 | shrink | 0.071675 | 0.220187 |
| Hold out evaluated mixture | 192 | pool | 0.070857 | 0.219339 |
| Hold out evaluated mixture | 192 | guard | 0.071071 | 0.219385 |
| Also omit middle20 in summary | 168 | select | 0.073385 | 0.224871 |
| Also omit middle20 in summary | 168 | shrink | 0.073998 | 0.223629 |
| Also omit middle20 in summary | 168 | pool | 0.073015 | 0.223013 |
| Also omit middle20 in summary | 168 | guard | 0.073389 | 0.223020 |
| Also omit middle20 in training | 168 | select | 0.073495 | 0.225110 |
| Also omit middle20 in training | 168 | shrink | 0.074022 | 0.223628 |
| Also omit middle20 in training | 168 | pool | 0.073031 | 0.223013 |
| Also omit middle20 in training | 168 | guard | 0.073405 | 0.223019 |

On identical evaluation cells, [the mean absolute movement in cell means](../../results/pool48/guard_sensitivity.csv) when removing middle20 from fitting fell from 0.0001282 pp for shrink to 0.0001050 for guard, down 18.06%. With double exclusion, both means improved over shrink in each stream. The advantage in absolute bias over select was only 0.000090 pp after pooling. Pool itself was slightly better than guard on both means in this subset.

## Coverage and measurement cost

Each row gives the smallest empirical coverage and smallest one-sided Wilson bound after adjusting across 3,264 exact cells. The two minima can occur in different cells. [XMC](../../results/pool48/stops.csv) uses the unchanged estimate labeled pool. [External](../../results/pool48/guard_external_stops.csv) uses guard.

| Panel | Stop | Cells | Lowest coverage | Lowest adjusted bound | Mean width |
|---|---:|---:|---:|---:|---:|
| XMC | 24 | 888 | 95.996% | 95.861% | 0.30291 |
| XMC | 36 | 888 | 95.778% | 95.574% | 0.30803 |
| XMC | 48 | 888 | 95.803% | 95.406% | 0.30995 |
| AuthentiMem | 24 | 200 | 97.000% | 95.938% | 1.24500 |
| AuthentiMem | 36 | 200 | 97.315% | 96.726% | 1.19750 |
| AuthentiMem | 48 | 200 | 97.505% | 97.198% | 1.10000 |

Both individual streams also passed. Their lowest adjusted bounds were 95.17% for XMC and 95.25% externally. The pooled minima across 192 single and 168 double exclusions both reached 97.017%, with separate adjusted bounds above 96%. The empirical results apply to resampling these records. New devices require independent validation.

Mean external width stayed at 1.18083 pp, 5.28% below taper. Mean coverage was 99.11%, so overcoverage persists. Ordinary draws averaged 45.08 boards and 306.25 reads. The union with reserved boards never exceeded 48. All 288 [cost entries per XMC method](../../results/pool48/cost.csv) matched shrink. Against fixed46 the XMC2015 cycle count fell 30.49% and XMC2016 modeled cost fell 28.63%.

## Reproduce the comparison

The following commands use only the standard library. The default external phase is guard. The first phase and XMC tables remain available.

```sh
python3 src/pool48.py --view aggregate --cohort combined
python3 src/pool48.py --view aggregate --cohort combined --group ordinary
python3 src/pool48.py --view aggregate --group loss158
python3 src/pool48.py --view aggregate --group other33
python3 src/pool48.py --view history --tight other33 --format csv
python3 src/pool48.py --view diagnosis --group loss158 --reference shrink --outcome loss
python3 src/pool48.py --view diagnosis --tight other33 --reference shrink --outcome gain
python3 src/pool48.py --view repeat --group other33 --reference shrink
python3 src/pool48.py --view fold_summary --scheme refit --group without_one --change middle20
python3 src/pool48.py --view fold_summary --scheme double --change all
python3 src/pool48.py --view sensitivity --change all
python3 src/pool48.py --view external_stops --method guard
python3 src/pool48.py --view double_stops --method guard_double
python3 src/pool48.py --view stops --method pool
python3 src/pool48.py --view budget
python3 src/pool48.py --phase first --view aggregate --cohort combined
python3 src/pool48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/pool48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
```

Regeneration requires the existing [data setup](../../README.md#data-and-attribution), historical comparison tables, NumPy, SciPy and a C++17 compiler. Without a compiler, pass `--portable` to the pilot, mixture and repeat commands. These are new draws from two existing AuthentiMem windows, including two extra compositions that remove 2/2/16 or 16/2/2 chips across three score bands. They do not constitute new devices.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/pool48_study.py --workers 3
python3.12 -B src/pool48_pilot.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/pool48_mixture.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/pool48_mixture.py --data raw/authentimem/data.mat --workers 4 --guard
python3.12 -B src/pool48_report.py
python3.12 -B src/pool48_repeat.py --data raw/authentimem/data.mat --workers 5
python3.12 -B -m unittest discover -s tests -p test_pool48.py
```
