# Confidence intervals without a calibration table from the measured panel

[Experiment reports](README.md) · [Korean edition](../ko/portable48.md)

[Project guide](../../README.md) · [Diagnosis](../../results/portable48/diagnosis.csv) · [Main comparison](../../results/portable48/check.csv) · [Costs](../../results/portable48/check_cost.csv) · [Small panels](../../results/portable48/check_small.csv)

**The 2015 calibration put most missed XMC2016 intervals too low.** A revised audit passed all 28 overall and all 28 early-stop checks on previously studied frames. Wider intervals and higher verification RMSE accompanied this change. Exact stopping counts and the temperature sweep still reveal failures. The original point estimator, stopping decision and same-panel tools are unchanged.

## Why coverage fell to 81.32%

The [eight-pair experiment](conditional48.md) draws eight board-pair scores independently with replacement, averages the middle two order statistics and adds a calibrated offset. Holding 600,000 assignments fixed isolates the two effects.

| Center from | Width from | Hits | Coverage | Entire interval low | Entire interval high |
|---|---|---:|---:|---:|---:|
| 2015 | 2015 | 487,933 | 81.322% | 105,515 | 6,552 |
| 2015 | 2016 | 512,008 | 85.335% | 82,464 | 5,528 |
| 2016 | 2015 | 563,671 | 93.945% | 19,246 | 17,083 |
| 2016 | 2016 | 570,303 | 95.051% | 14,794 | 14,903 |

The [mean minus median pair score](../../results/portable48/distribution.csv) grew from 0.2465 to 0.4688 percentage points (pp). The 99th percentile rose from 16.88% to 18.57%. A center based on the middle scores missed more of the upper tail. The offset shifted from +0.2048 to +0.3693 pp, while half-width changed by only 0.0250 pp. This statistical explanation cannot identify a physical cause. Boards overlap across campaigns. The 2016 table enters this diagnostic only.

## Evaluation sequence

The target averages all 36 pair scores across all boards in a fixed nine-position frame. The balanced three-position design checks the standard error at 24 and 36 boards, stopping at 48 if needed. Targets control stopping without imposing a width limit. A pass requires the entire 95% Wilson interval for simulated coverage inside [94.5%, 95.5%]. Invalid intervals count as misses. There is no simultaneous or distribution-free guarantee. Overall and early (24 or 36) paths are scored separately. The STM32 0.2 pp early check uses a separate rejection replay with 119,002 accepted paths in the final comparison.

1. [Source screen](validation/PORTABLE48_PLAN.md). XMC2015 scores and the shared XMC pricing model admitted 24 of 35 candidates. The cheapest used 24 boards × 48 random bit comparisons. It passed 4/28 overall and 3/28 early checks on transfer. [Selection](../../results/portable48/selection.csv) · [Transfer](../../results/portable48/coverage.csv) · [Rare replay](../../results/portable48/rare_coverage.csv)
2. [Revision](validation/PORTABLE48_FOLLOWUP.md). Development used the observed failures. The primary procedure passed 28/28 overall and early checks on [two new seeds](../../results/portable48/summary.csv).
3. [Comparison](validation/PORTABLE48_BUDGET.md). Two further seeds confirmed the primary result. The lower-cost candidate passed 28 overall and 27 early checks. XMC 0.2 pp with 30 boards gave 94.510% early coverage with Wilson bounds of 94.408–94.611%.
4. [Final XMC replay](../../results/portable48/lean.csv). Keep the lower-cost choices except at 0.2 pp, where 36 boards replace 30. Two seeds give 500,000 assignments each on XMC2016 alone. New seeds measure stability on existing hardware.

## Choosing a plan

Select a plan before observing outcomes. The estimator uses no panel reference, calibration table or device name. Frame size and acquisition protocol can still act as proxies for device family.

| Records and frame | Primary | Lower cost | Final cost rule (`lean`) |
|---|---|---|---|
| Existing 84-board calendar with earlier records on 48 slots | Impute | Same | Same |
| Other frames with 48 ≤ N ≤ 96 | 24 boards × 6 positions | 24 × 5 | 24 × 5 |
| N > 96, 0.5 and 0.4 pp | 36 boards × 32 bit comparisons | 24 × 48 | 24 × 48 |
| N > 96, 0.3 pp | 36 × 32 | 30 × 32 | 30 × 32 |
| N > 96, 0.2 pp | 36 × 32 | 30 × 32 | 36 × 32 |
| Small UNO panels | Four pairs per board | Three | Three |

**Calendar.** Use the [missing-day correction](conditional48.md) only with matching prepaid records. Estimate the last-day increment from the prefix and apply it to remaining incomplete triples. Already scheduled records have zero incremental cost.

**Position subsets.** Independently sample five or six distinct positions per board. Compute all their pair percentages. Combine [pair overlap estimates](../../src/budget48_method.py) of within-board variance with the finite-board correction and use a Student critical value at 23 degrees of freedom.

**Bit comparisons.** Reserve all nine records on the prefix. Independently draw uniform position pairs and bit indices with replacement. With $c_i$ mismatches in $m$ requests, set $y_i=100c_i/m$ and $w_i=y_i(100-y_i)/(m-1)$. For $n$ audit boards use sample variance $s_y^2$ with divisor $n-1$.

$$\widehat V=(1-n/N)s_y^2/n+\bar w/N.$$

Apply the [skewness and kurtosis adjustment](../../src/budget48_method.py). Conditional on the records, each count is binomial with probability equal to that board's mismatch fraction. Historical replays simulate this law from per-board aggregates. Live calculations use observed counts. Bit requests are independent of the stopping randomization but the boards overlap. The zero-cost `reuse` control draws only from the three assigned positions.

Bit sampling adds noise. It saves no reads relative to full scoring of the same prefix. Savings come mainly from using fewer boards. Retain the original point estimate. Audit RMSE describes a separate mean which can differ from the midpoint of a skew-adjusted interval.

## Coverage, cost and precision

The primary comparison uses two seeds × 300,000 assignments per frame, shared across targets. Five TalTech configurations reuse the same chips. Price the union of original and audit position requests per slot for up to 5,000 assignments per seed and stratum. XMC and TalTech pay through the last required power cycle. STM32 pays by recorded day. The peak union was 48 boards. Prices use the [base assumptions](../../cost_inputs.json).

| Compared with 46 × 7 | Early passes | Mean added charge | Mean width in pp |
|---|---:|---:|---:|
| XMC2016 | 1/4 → 4/4 | ₩506,365 → ₩245,902 | 0.912 → 2.560 |
| STM32 | 2/4 → 4/4 | ₩68,547 → ₩0 | 0.714 → 0.968 |
| TalTech | 20/20 → 20/20 | 246.65 → 29.75 cycles | 0.080 → 0.217 |

The five-position alternative averaged 26.93 extra cycles and 0.235 pp width on TalTech. The primary passed 35/43 observed exact-stop checks. Six XMC checks had upper bounds above tolerance. Two STM32 cells had only 671 and 14 observations.

| XMC target, pp | Audit slots | Overall | Early | Early Wilson bounds | Added KRW, 46 × 7 → final |
|---|---:|---:|---:|---:|---:|
| 0.5 | 24 | 94.976% | 94.960% | 94.915–95.005% | 724,651 → 3,068 |
| 0.4 | 24 | 94.976% | 94.760% | 94.708–94.811% | 582,964 → 3,863 |
| 0.3 | 30 | 95.219% | 94.875% | 94.816–94.934% | 427,574 → 105,340 |
| 0.2 | 36 | 95.268% | 94.679% | 94.601–94.756% | 277,355 → 143,091 |

In this [final XMC replay](../../results/portable48/lean_cost.csv), the equal-target mean additional charge fell 87.31% from ₩503,136 to ₩63,840. Total cost fell 22.71% from ₩1,934,185 to ₩1,494,890. Width grew from 0.911 to 2.700 pp and audit RMSE rose from 0.194 to 0.647 pp. This comparison does not hold precision constant or establish global optimality. Only 5/12 exact-stop cells passed. At 0.4 pp, the 24-board stratum covered 94.434% and the 36-board stratum covered 95.978%. Pooling hides that split.

## Arduino UNO

[Pratihar et al.](https://github.com/SEAL-IIT-KGP/The-SRAM-PUF-Calibration-Chronicles) supply two groups of 10 and 8 boards. Align 1,024 addresses (665–1688) with eight bits each. Sort the 15 recordings numerically and select ordinal repeats 2–10. Draw $r$ independent pairs with replacement per board. Center the interval at the mean of board means. Use half-width $t_{0.975,N(r-1)}\sqrt{\overline{s_i^2}/(Nr)}$ with within-board sample variances.

The [locked test](../../results/portable48/external.csv) with four full scores per board gave 91.961% and 94.508%. Neither Wilson interval passed. On the 10-board panel, three boards had pair-score standard deviations above 0.9 pp while the other seven stayed below 0.18 pp. The Student approximation can be inaccurate under such unequal variances. The revision samples 128 bit indices with replacement per requested pair. This adds variance and leaves acquisition costs unchanged at a fixed request count.

| [Confirmation](../../results/portable48/check_small.csv) | Four requests | Three requests | Records for three | Three-request width, pp |
|---|---:|---:|---:|---:|
| 10 boards, room | 94.700% | 94.638% | 47.64 of 90 | 1.160 |
| 8 boards, room | 94.774% | 94.754% | 38.12 of 72 | 1.150 |
| Temperature sweep | 91.650% | 90.831% | 47.64 of 90 | 5.361 |
| Voltage sweep | 94.642% | 94.578% | 38.12 of 72 | 1.613 |

Three requests require about 92.35 of 100 and 73.89 of 80 room-condition cycles when skipped repeats count. Storage savings overstate physical savings. No currency cost is assumed. The [nine levels](../../results/portable48/levels.csv) per sweep span the available range. The sweeps reuse boards and have a different reference across levels. Sampling distinct boards within all 36 pairs gave 83.29–91.22% for temperature. No tested sparse procedure passed there. If all nine records on all boards are available, compute the exact finite-frame mean.

The UNO follow-up is exploratory. Neither group can validate the 24/36/48 stopping rule. An independent large frame is still needed.

## CLI

Run from the repository root. With no arguments the CLI displays primary early checks. `summary` shows the development replay. Use `check` and `check_cost` for the paired comparison and `lean` and `lean_cost` for the final XMC check. CSV and JSON include all fields.

```sh
python3 src/portable48.py --view check --policy primary --stop early
python3 src/portable48.py --view check --policy budget --chip XMC2016 --target-rmse 0.2
python3 src/portable48.py --view lean --stop 36 --format csv
python3 src/portable48.py --view check_small --method sample3
python3 src/portable48.py --total 143 --policy lean --target-rmse 0.2 --schedule --addresses 1308000 --seed 42 --format csv
python3 src/portable48.py --total 143 --policy lean --target-rmse 0.2 --scores examples/portable48_counts.json
python3 src/portable48.py --total 84 --calendar --scores examples/portable48_calendar.json
python3 src/portable48.py --total 50 --schedule --seed 42 --format json
python3 src/portable48.py --total 10 --schedule --addresses 8192 --seed 42 --format json
```

Set the seed and random board order in advance. Reserve the union of records before earlier observations become unavailable. `--total` is the frame size. Positions and slots start at one. Bit indices start at zero. For `reuse`, indices 1–3 refer to each board's assigned triple. Repeated requests count repeatedly in the estimator. Store each physical record once.

Pass a JSON file or `--scores -` for stdin. Use one count per slot for prefix methods. For `five` or `six`, provide 24 rows of pair percentages in lexicographic order among the sorted selected positions. For `sample3` or `sample4`, supply one row per board with one count from 0 to 128 per request. For `by_pair2` through `by_pair4`, provide 36 rows of full percentages in plan order. The [calendar example](../../examples/portable48_calendar.json) includes date order, stopped prefix, remaining scores and earlier pair scores. The [count example](../../examples/portable48_counts.json) is synthetic.

## Reproduction

Use the environment in the [project guide](../../README.md). Rare replay requires a C++17 compiler. These commands overwrite the corresponding CSV files. Keep the pinned archive outside the checkout.

```sh
python3.12 -B src/portable48_diagnosis.py
python3.12 -B src/portable48_fit.py 3
python3.12 -B src/portable48_study.py 3
python3.12 -B src/portable48_study.py 5 --rare
curl -fL https://raw.githubusercontent.com/SEAL-IIT-KGP/The-SRAM-PUF-Calibration-Chronicles/b67b770c1f883f8cc6dce41206c859db0cc15307/Raw_data_UNO.zip -o ../uno.zip
python3.12 -B src/portable48_uno.py ../uno.zip 3
python3.12 -B src/portable48_followup.py 3
python3.12 -B src/portable48_sweeps.py ../uno.zip 3
python3.12 -B src/portable48_confirm.py 3
python3.12 -B src/portable48_confirm.py 3 ../uno.zip
python3.12 -B src/portable48_lean.py
python3.12 -B -m unittest discover -s tests -p test_portable48.py
```

Random seeds are 20270911 and 20270921 for diagnosis, 20271102 for the source screen, 20271211 and 20271221 for transfer, 20280111 and 20280121 for revision, 20280211 and 20280221 for confirmation, and 20280311 and 20280321 for final XMC replay. The archive SHA-256 is `20178610ee0451a7a9f62f28b15e0492c8be35e769d7cc4bbc04398491e03916`.
