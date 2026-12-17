# Additional measurements for a 95% interval within 48 boards

[Experiment reports](README.md) · [Korean edition](../ko/budget48.md)

Fixed STM32 designs passed without further reads. For rare stops on an already calibrated panel, the directional interval cost least and stayed narrow. Without a calibration table, eight independently assigned pairs were inexpensive on STM32. No shared design met every stopping condition across families.

## Experimental criteria

- Retain the [point estimates and cost plans](efficiency.md), [previous intervals](intervals.md) and [directional intervals for rare stops](interval_extension.md). Keep audit scores out of the stopping decision. Estimate the same population mean on a separate sample, except for the fixed calendar design. Replacing the original point with an audit mean would change RMSE and exceedance.
- The target averages the 36 pairs of nine positions over all 143 XMC2016, 84 STM32 or 50 TalTech boards. The five TalTech configurations share chips. Limit the union of original and audit boards to 48 distinct devices, with no separate read cap.
- Require the entire 95% Wilson interval for empirical coverage inside 94.5–95.5%. This practical criterion differs from a lower bound of 95%, compatibility with 95%, or simultaneous control across all settings.
- Report overall, early and exact-stop outcomes. Overall results repeat each of seven panels across four targets because the audit sample stays fixed. Conditional subsets vary by target. These are reassignments of public records.

## Cost selection under family holdout

The [prespecified plan](validation/BUDGET48_PLAN.md) combined eight board counts and six position counts with Student and skew-adjusted Cornish–Fisher intervals. Keep designs passing all training panels on 160,000 development trials. Divide incremental cost by the adaptive read-skipping baseline for each target. Average with equal weights over targets, panels within family, then families. Break cost ties by narrower mean width. TalTech uses read ratios. Minima apply only to this grid.

| Evaluation | Overall passes | Early passes | Passes by stop | XMC2016 overall coverage |
|---|---:|---:|---:|---:|
| Largest training-family multiplier | 0/28 | 0/28 | 0/43 | 78.169% at 0.4 pp |
| Family excluded, `holdout` | **24/28** | 22/28 | 25/43 | 83.644% |
| All panels, 40 × 8 `shared` | 28/28 | 22/28 | 22/43 | 94.674% |
| Same 40 × 8 with t, `shared_t` | 24/28 | 22/28 | 23/43 | 89.263% |
| Post-hoc 46 × 7 `sensitivity` | 28/28 | 23/28 | 22/43 | 94.940% |
| Separate 288 pairs, `cf_288` | 7/7 panels | 27/28 | 38/43 | 95.297% |

The original and 288-pair figures use separate assignments from the [earlier transfer](../../results/interval_extension/coverage.csv) and [independent audit](../../results/interval_extension/audit.csv) studies. The latter can exceed 48 boards. The first locked designs used two runs of 150,000 each and post-hoc designs two of 300,000. Shared designs passed 20 and 28 cells by run. Holdout designs passed 16 and 24. The table pools runs. Post-hoc designs passed 28 in both.

After the [candidate lock](https://github.com/Kowntaewook/sram-puf-cli/commit/fd9881c9d4a9ee6976143b8816213167ff8558aa), we corrected the [score lookup](../../src/budget48_study.py) to match rounding at the stopping threshold. Development and selection tables were unchanged. [Tests](../../tests/test_budget48.py) distinguish the threshold and the next higher value at 24 and 36.

### Why XMC remained difficult

The [selection table](../../results/budget48/selection.csv) shows that only 5 of 96 candidates passed across all panels, selecting 40 × 8. Omitting STM32 or TalTech gave the same choice. Omitting XMC admitted 47 candidates, selecting 24 × 6 with a t interval. Of 16.356% XMC misses, 16.235 pp had the entire interval below the reference despite mean bias near 0.00001 pp.

Board means in XMC had standardized third moment 3.71. The chance of missing every one of the 15 boards above 5% is `C(128,n)/C(143,n)` without replacement. It is 5.42%, 0.53% and 0.20% at 24, 40 and 46 boards. This threshold is descriptive. At 40 × 8, accounting for skewness increased mean width from 0.784 to 0.963 pp and coverage by 5.41 pp.

The [post-hoc safeguard](validation/BUDGET48_CHECK.md) required at least 18 pairs per board and binomial probability ≤5% of seeing fewer than two members of a 10% subgroup. Skew-aware candidates selected [46 × 7 in each family holdout](../../results/budget48/sensitivity_choice.csv). Observing XMC influenced this restriction, so 28/28 is exploratory.

Early misses in the [sensitivity analysis](../../results/budget48/sensitivity.csv) include XMC at 0.4, 0.3 and 0.2 pp with 94.27%, 93.05% and 90.99%, and STM32 at 0.3 and 0.2 with 93.02% and 81.98%. The last is 373/455 ordinary paths. Small prefix dispersion triggers early stopping, and those boards enter the audit again. Fresh position draws alone leave that dependence.

## Preserving STM32 savings

The [fixed calendar designs](../../results/budget48/coverage.csv) use already assigned dates. With three dates, retain all three pair scores per board or the original bit records to avoid additional reads.

| Target RMSE | Assignment | New coverage | Mean width | Sample mean RMSE | Exceedance | Added cost |
|---|---|---:|---:|---:|---:|---:|
| 0.5 pp | 26 × 5 | 94.979% | 1.198 pp | 0.292 pp | 8.715% | ₩0 |
| 0.4 pp | 30 × 3 | 95.164% | 1.103 pp | 0.269 pp | 13.794% | ₩0 |
| 0.3 pp | 44 × 3 | 95.302% | 0.789 pp | 0.194 pp | 12.165% | ₩0 |

At 0.4 pp, ₩1,049,862 against ₩1,620,273 for 48 boards and 144 reads preserves the [35.20% saving](efficiency.md). The earlier same-panel interval gave 94.986% coverage and 1.053 pp width. The new method requires no known mean at a slightly larger width. These are separate assignments.

## Rare STM32 paths

Compare the [same 238,523 early paths](../../results/budget48/rare.csv) at 0.2 pp, combining 100,634 at 24 and 137,889 at 36 with their observed frequencies. [Added cost](../../results/budget48/rare_cost.csv) is the mean increment above adaptive read skipping on these paths.

| Method | Coverage | 95% Wilson bounds | Mean width | Added cost |
|---|---:|---:|---:|---:|
| Pooled width | 67.483% | 67.295–67.671% | 0.650 pp | ₩0 |
| Same-panel directional | **95.026%** | 94.938–95.113% | **0.896 pp** | **₩0** |
| Shared 40 × 8 | 73.104% | 72.926–73.282% | 0.641 pp | ₩68,007 |
| 8 independent pairs | **95.154%** | 95.067–95.240% | 2.980 pp | **₩3,439** |
| 12 independent pairs | 94.935% | 94.846–95.022% | 2.298 pp | ₩5,132 |

Retain [directional calibration](../../results/interval_extension/rare.csv) when available. The shared audit mean had bias +0.172 pp and eight independent pairs −0.001 pp. The latter's audit RMSE was 0.657 pp against 0.313 pp for the original point. Keep the eight pairs for interval estimation only.

In [STM32 development](../../results/budget48/alternatives.csv), four and six pairs overcovered at 96.119% and 95.583%. Of eight, ten and twelve passing choices, eight had the lowest overall added cost.

| Target and stop | Trials | Coverage | 95% Wilson bounds | Decision |
|---|---:|---:|---:|---|
| 0.2 pp · 24 boards | 100,634 | 95.205% | 95.072–95.336% | Pass |
| 0.2 pp · 36 boards | 137,889 | 95.117% | 95.002–95.230% | Pass |
| 0.5 pp · 36 boards | 89,353 | 95.243% | 95.101–95.380% | Pass |
| 0.4 pp · 48 boards | 10,162 | 95.217% | 94.785–95.616% | Miss |
| 0.4 pp · 48 boards, further check | 41,211 | 95.035% | 94.821–95.241% | Pass |

The [additional check](../../results/budget48/rare_check.csv) uses separate streams without pooling the original 10,162. Only 219 of 300,000 ordinary paths stopped early at 0.2 pp. Eight pairs gave 93.607%, missing the criterion. Conditional samples were excluded from ordinary totals. Reaching 48 can be rare without being early.

### Can eight pairs transfer?

The [transfer comparison](../../results/budget48/transfer.csv) applied identical sampling and t intervals. Overall coverage was 95.172% on STM32, 68.011% on XMC and 91.872–94.573% on TalTech. Only STM32 passed. Twelve pairs passed on STM32 and TalTech SRAM only and reached 63.492% on XMC. Eight draws with replacement miss all 15 high boards with probability about 41.21%. Stopping independence cannot ensure an adequate small-sample t approximation.

## Additional cost

The [cost table](../../results/budget48/cost.csv) deduplicates original and audit requests by board and position. Apply [base rates](../../cost_inputs.json) to acquisition, reads and setup, round up to KRW per trial and average. Use the first 5,000 trials per seed, or up to 5,000 per seed and rare stratum. SEs reflect reassignments only. Reprice the over-cap 288-pair control jointly with original requests.

| Family and target | Extra audit | Mean combined boards | Added cost | Overall coverage | Early coverage |
|---|---|---:|---:|---:|---:|
| XMC 0.4 pp | 288 pairs | 128.36 | ₩3,930,083 | 95.30% | 95.32% |
| XMC 0.4 pp | Holdout 24 × 6 | 32.64 | ₩2,252 | 83.64% | 78.96% |
| XMC 0.4 pp | Shared 40 × 8 | 42.28 | ₩400,836 | 94.67% | 93.69% |
| XMC 0.4 pp | Post-hoc 46 × 7 | 46.58 | ₩579,124 | 94.94% | 94.27% |
| STM32 0.2 pp | 288 pairs | 82.84 | ₩1,173,874 | 94.998% | 94.67% |
| STM32 0.2 pp | 8 independent pairs | 48 | ₩3,326 | 95.17% | 93.61% |
| STM32 0.2 pp | 12 independent pairs | 48 | ₩4,965 | 94.91% | 92.69% |

These are ordinary assignments. STM32 early coverage of 94.67% for 288 pairs missed because only 300 paths were observed. The [46-board replay](../../results/budget48/sensitivity_cost.csv) uses different seeds and slightly different baseline charges. Relative to 288 pairs, the shared XMC design saved 89.80% of additional charges, and independent STM32 eight-pair sampling saved 99.72%. Including the original plan, the shared XMC design increased cost from ₩1,342,372 to ₩1,743,208. Accuracy preservation refers only to the retained point estimate. No width equivalence was established.

- Adaptive STM32 reserves records before day nine. It uses 48 boards and 136, 140 or 144 reads at stops 24, 36 or 48. Fixed plans acquire only required boards. Adding 288 pairs to 30 × 3 needs 82.26 boards on average and ₩1,718,480 extra.
- XMC runs through the last needed cycle among 2, 14, 26, 39, 51, 64, 76, 89 and 101. Schedule audit boards before acquisition and respect daily capacity. TalTech counts cycles through the last assigned position in 2–10. At SRAM target 0.4 pp, 288 pairs add 278.88 cycles and the shared design 192.39.

## Interval calculation and the cap

### Sampling boards without replacement

Before measuring, assign 48 unique boards uniformly from N in random order. For each of the first n, draw k distinct positions independently. Let y be the within-board mean over selected pairs, w the estimated variance from position sampling and s² the sample variance of y.

```text
SE² = (1 − n/N) × s²/n + mean(w)/N
```

The first term uses a [finite-population correction](https://online.stat.psu.edu/stat506/Lesson01). Applying it to all of s² would overreduce position sampling variance, which the second term restores. Pairs within a board share a sampling unit.

For k ≥ 4, subtract an unbiased estimate of the squared nine-position board mean from y² to get w. Of 36 pairs, 21, 14 and 1 share zero, one and two positions with a given pair. Average observed pair products within each overlap class and weight by 21/36, 14/36 and 1/36. Retain negative individual w values. At k = 9, w is zero. The [verification code](../../src/budget48_study.py) checks every subset. At k = 3 disjoint pairs are unavailable, so use 8/9 of pair sample variance under an additive-position approximation.

Use n−1 degrees of freedom for t. The `cf` option adapts the [Cornish–Fisher approximation (10)](https://www.mdpi.com/2073-8994/16/11/1424) with skewness, excess kurtosis and the above SE. This combination is experimental. See the [implementation](../../src/budget48_method.py).

### Up to twelve independent pairs

The first 36 slots determine whether sampling continues. Using fresh randomness, draw population labels with replacement and uniform position pairs. Labels 1–36 use their existing slots. Map each new larger label to the next unused slot in a random permutation of 37–48. Repeated labels reuse the same slot.

Conditional on the first 36, the remaining twelve are the beginning of a random permutation of the rest of the frame. At most twelve new labels can arise. Lazy assignment therefore has the same distribution as generating that complete permutation upfront. For fixed records this gives population draws independent of stopping. Include every repeat in estimation and bill it once. Arbitrary tail selection or sampling only from 48 slots invalidates this argument.

## CLI and reproduction

The standard-library CLI pools evaluation seeds by default. Use `--sample fresh` or `--sample confirm` for separate runs and JSON or CSV for export. `rare-check` uses a separate sample. `selection` shows frozen choices.

```sh
python3 src/budget48.py
python3 src/budget48.py --view selection
python3 src/budget48.py --view coverage --method calendar
python3 src/budget48.py --view early --method holdout --chip XMC2016
python3 src/budget48.py --view stops --method sensitivity --target-rmse 0.4
python3 src/budget48.py --view cost --chip XMC2016 --target-rmse 0.4
python3 src/budget48.py --view rare --method reserve_8
python3 src/budget48.py --view rare-cost --target-rmse 0.2
python3 src/budget48.py --view rare-check --format json
```

`--total` gives the frame size. `board_slot` is the preassigned slot 1–48 and `positions` index 1–9. Use independent audit randomness. Sort selected positions and list pair percentages lexicographically, e.g. (1,3), (1,7), (3,7). `--scores` takes a JSON list of board rows. Independent pairs use a single array in request order. Values run from 0 to 100. The last command uses example values.

```sh
python3 src/efficiency.py --chip STM32 --view schedule --seed 42
python3 src/budget48.py --schedule --method shared --total 143 --seed 329
python3 src/budget48.py --schedule --method reserve_8 --total 84 --seed 107 --format json
echo '[3.8,5.0,3.9,6.2,4.5,7.1,3.2,5.8]' | python3 src/budget48.py --scores - --method reserve_8 --total 84
```

Reproduce the [initial analysis](validation/BUDGET48_PLAN.md) and [additional analysis](validation/BUDGET48_CHECK.md) in order from the root using Python 3.12, NumPy 1.26.4 and a C++17 compiler. Numbers specify workers. Rare filtering requires many draws. Commands rewrite CSVs and verify the selection and code hashes. The final transfer run followed a 30,000-draw pilot and applied eight and twelve pairs unchanged to earlier assignments.

```sh
export OPENBLAS_NUM_THREADS=1
python3.12 -B src/budget48_study.py 5
python3.12 -B src/budget48_report.py 4
python3.12 -B src/budget48_rare.py 7
python3.12 -B src/budget48_check.py 3
python3.12 -B src/budget48_check.py 7 --rare
python3.12 -B src/budget48_transfer.py 3
python3.12 -B -m unittest discover -s tests -p test_budget48.py
```
