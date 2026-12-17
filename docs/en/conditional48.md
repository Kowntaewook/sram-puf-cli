# Revisiting five early-stop failures and the XMC eight-pair audit

[Experiment reports](README.md) · [Korean edition](../ko/conditional48.md)

With a calibration table from the same panel, all five conditions passed within 48 boards at zero marginal measurement cost. The previous directional calibration also passed at zero added cost. The new intervals were 6.1–71.6% narrower.

Without that table, reusing prepaid records on 48 STM32 boards passed two checks. Applying XMC2015 ranks in 2016 failed badly. Do not apply narrow same-panel intervals directly to new hardware.

## What changed?

Freeze the five early misses of the [46 × 7 audit](budget48.md). Compare identical paths on fresh seeds. The reference averages all 36 pairs of nine positions on all boards. A pass requires the entire 95% Wilson interval for empirical coverage inside 94.5–95.5%. Coverage can be below 95% and still pass.

| Panel and target | Early stops | 46 × 7 | Earlier directional | New interval | New 95% Wilson bounds | Directional → new width (pp) |
|---|---:|---:|---:|---:|---:|---:|
| XMC2016 0.4 pp | 428,322 | 94.263% | 94.947% | **95.021%** | 94.955–95.085% | 0.633 → 0.246 |
| XMC2016 0.3 pp | 319,003 | 93.019% | 94.992% | **95.041%** | 94.966–95.116% | 0.679 → 0.236 |
| XMC2016 0.2 pp | 193,802 | 90.963% | 95.051% | **94.948%** | 94.850–95.045% | 0.819 → 0.233 |
| STM32 0.3 pp | 279,852 | 93.207% | 95.109% | **95.086%** | 95.005–95.165% | 0.965 → 0.868 |
| STM32 0.2 pp · separate rare replay | 238,957 | 79.886% | 95.098% | **95.030%** | 94.942–95.116% | 0.896 → 0.841 |

The [ordinary evaluation](../../results/conditional48/coverage.csv) uses 300,000 assignments per seed. The [rare sample](../../results/conditional48/rare_coverage.csv) filters 320 million paths, retaining 100,760 stops at 24 and 138,197 at 36. Preserve their observed frequencies. Each of the five cells passed in both runs. The earlier STM32 81.978% at 0.2 pp came from 455 ordinary paths. Recalculate the reference audit on the same rare paths for comparison.

### Remaining ordinary misses

| Pooled ordinary assignments | 46 × 7 | New interval in five cells |
|---|---:|---:|
| Overall | 28/28 | 28/28 |
| Before 48 | 23/28 | 27/28 |
| Separate 24, 36 and 48 | 22/43 | 33/43 |

- STM32 at 0.2 pp covered 466/490 early paths (95.102%, Wilson 92.816–96.687%). Keep rare results outside ordinary pass counts.
- Retain the same 46 × 7 intervals and costs on 23 other cells. None of the pooled passes regressed. Four targets can share an audit and the five TalTech configurations share chips. On the second seed alone unchanged RF m4_b missed all four targets with upper Wilson endpoint 95.5065%.
- XMC at 0.2 pp and 36 boards gave 94.7565% among 28,969 paths but missed at a lower endpoint of 94.4938%. After locking a [follow-up plan](validation/CONDITIONAL48_CHECK.md), generate four million new assignments. In the [separate check](../../results/conditional48/precision.csv), 194,799 matching paths gave 92.917% with 46 × 7 and 94.899% (94.800–94.996%) with the new interval. Keep the denominators separate.

## Why did the five cells miss?

Reconstruct hits in the two [previous assignments](../../results/budget48/sensitivity.csv). The prefix boards determining when to stop also enter the audit. Selecting stops with small SE can remove extreme values in either direction.

For each path, subtract the reference from the mean of nine-position board scores in the first n and remaining 46−n slots. Weight these errors by n/46 and (46−n)/46. The remainder measures using seven of nine positions. The table gives the mean early-path [decomposition](../../results/conditional48/causes.csv).

| Family and target | Prefix (pp) | Tail (pp) | Position subset (pp) | Main miss direction |
|---|---:|---:|---:|---|
| XMC 0.4 | −0.0451 | +0.0089 | +0.0002 | Too low 5.20% |
| XMC 0.3 | −0.0762 | +0.0131 | +0.0002 | Too low 6.63% |
| XMC 0.2 | −0.1099 | +0.0188 | +0.0001 | Too low 8.81% |
| STM32 0.3 | +0.0513 | −0.0134 | +0.0000 | Too high 4.75% |
| STM32 0.2 | +0.1639 | −0.0333 | +0.0003 | Too high 17.14% |

Randomly shuffle early labels while preserving their count. The first four cells recover to 94.89–95.07%. The last has only 455 paths and reaches 96.48%. These checks identify an effect of path selection. They cannot establish small position-sampling variance.

## Same-panel intervals

Keep the original stopping rule and point. At 24 or 36, sort the board triple scores and trim symmetrically to obtain mean A. Compare [five candidates](../../results/conditional48/choices.csv) removing zero to four observations per side per block of twelve. Choose the smallest distance between the 2.5% tail ranks. On an independent calibration draw, compute A minus the reference.

With m errors take rank `floor((m+1)/40)` from the bottom and top as L and U. Report `[A−U, A−L]`. At 48 retain the earlier panel interval. Freeze [selection and calibration](../../results/conditional48/calibration.csv) before evaluation.

At XMC 0.4 pp and 24 boards, remove four scores on each side. Endpoints lie 0.261–0.517 pp above A. The original point can lie outside the interval. Its RMSE and exceedance remain fixed. We checked equality for `conditional` and `directional`. The `raw_rank` control applies the same ranks without trimming.

The `history` variant transferred 2015 ranks to 2016. At 0.4, 0.3 and 0.2 pp early coverage fell to 15.224%, 12.918% and 10.675%. Even partially overlapping hardware can have shifted error distributions. We did not match rows across years. Before testing we removed reads of the 2016 score matrix from historical assignment generation and replicated the historical choices and ranks using 2015 only.

## Why did eight independent XMC pairs cover only 68.01%?

[Reconstructing 300,000 draws](../../results/conditional48/tail.csv) gives 204,034 hits. Mean bias was just +0.0008 pp, yet 95,950 of 95,966 misses lay below the reference. Rare large scores lift the average. Missing them makes both sample mean and SD small.

- Among 222,451 draws with no score above 8%, coverage was 56.864%. These paths accounted for 95,956 misses.
- Of these misses, 59,978 sampled no board whose mean exceeded 5%. Another 35,978 drew such a board but missed the large pair. These thresholds are retrospective diagnostics only.

| Same 600,000 eight-pair draws | Coverage | Mean width (pp) |
|---|---:|---:|
| Existing t interval | 67.969% | 2.902 |
| Error ranks on the eight-pair mean | 95.041% | 3.536 |
| Middle two and same-panel ranks | **95.050%** | **0.843** |
| XMC2015 ranks only | 81.322% | 0.793 |

The same independent draws serve all three targets. Applying a table to existing scores needs no additional reads. Obtaining the eight pairs still costs money. Same-panel error ranks supply the missing tail information. The middle two scores alone cannot identify the population mean. If an interval can use the stopped records and existing calibration, no separate pairs are needed.

## STM32 without a panel table

Before day nine, acquire earlier records from all 48 adaptive slots. At an early stop, some later boards have only two records. Among prefix boards assigned day nine, average the difference between the complete triple mean and the earlier pair score. Add this difference to incomplete later scores. Use actual triple scores elsewhere.

Let f be the smaller of the stop and 36 and h = 48−f. The first f boards represent their observed share of 84. The remainder represents the other boards. Even a 48-board stop is determined by the first 36, so split 36/12 then without imputation. Let F and B be the two means and s the tail sample SD.

```text
w = f/84
audit mean = w × F + (1−w) × B
half-width = t(0.975, h−1) × (1−w) × s × sqrt((84−48)/((84−f) × h))
```

This approximation omits some uncertainty from imputation and prefix position selection. STM32 informed pilot selection, so successful replay without a table cannot establish transfer.

| STM32 early | Target 0.3 pp | Rare 0.2 pp | Width at 0.2 pp | Added at 0.2 pp |
|---|---:|---:|---:|---:|
| Use two dates directly | 94.379% | 93.730% | 1.105 pp | ₩0 |
| Impute date difference | **94.911%** | **95.164%** | 1.112 pp | **₩0** |
| Read through day nine | 95.008% | 95.188% | 1.163 pp | ₩1,785 |
| 8 independent pairs | 95.208% | 95.140% | 2.981 pp | ₩3,438 |

Imputation reduced rare-path mean bias from −0.116 to −0.019 pp. Coverage at 24 and 36 was 95.194% and 95.142%. On the 490 ordinary early paths at 0.2 pp, 457 hits gave 93.265%, a miss. Keep this separate from the [44 × 3 fixed design](efficiency.md), which uses another acquisition order.

## Costs

The [ordinary cost comparison](../../results/conditional48/cost.csv) combines original and audit requests by board and position. Use up to 5,000 paths per seed and cell. Apply [base rates](../../cost_inputs.json), round up each invoice to KRW and average. No money was spent.

| Family and target | Original cost | Add 46 × 7 | Add 8 pairs | Add same-panel interval |
|---|---:|---:|---:|---:|
| XMC 0.4 | ₩1,345,601 | ₩581,038 | ₩184,557 | ₩0 |
| XMC 0.3 | ₩1,511,065 | ₩430,027 | ₩138,050 | ₩0 |
| XMC 0.2 | ₩1,669,040 | ₩288,632 | ₩86,827 | ₩0 |
| STM32 0.3 | ₩1,619,582 | ₩68,035 | ₩3,388 | ₩0 |
| STM32 0.2 | ₩1,620,271 | ₩67,574 | ₩3,336 | ₩0 |

[Rare-path charges](../../results/conditional48/rare_cost.csv) differ from the overall averages above. Zero incremental cost assumes the boards, records and any required calibration already exist. A new table requires knowing the entire panel reference. The cost of initially acquiring it is excluded. This study uses public records. The cap is the union of distinct boards in each trial. Charges outside the five cells remain unchanged.

## CLI and reproduction

The standard-library CLI distinguishes ordinary `general` and conditional `rare` samples. Filter with `--sample fresh`, `--sample confirm`, `--view early` (ordinary only) or `--view rare`.

```sh
python3 src/conditional48.py
python3 src/conditional48.py --view causes --stop early
python3 src/conditional48.py --view tail
python3 src/conditional48.py --view pairs
python3 src/conditional48.py --view early --method conditional
python3 src/conditional48.py --view cost --chip XMC2016 --target-rmse 0.4
python3 src/conditional48.py --view rare --stop 36
python3 src/conditional48.py --view rare-cost
python3 src/conditional48.py --view precision --target-rmse 0.2 --stop 36
```

`--scores` takes triple scores up to the stop. `--order` supplies positions 1–9 in design order. `--pairs` takes eight XMC2016 percentages in request order from the [independent assignment](budget48.md). The eight numbers below illustrate the format.

In the [STM32 example](../../examples/conditional48_stm32.json), `prefix` holds the first 36 triple scores and `remaining` contains the last twelve. Use earlier pair scores for boards missing day nine and complete triples elsewhere. `early_pairs` contains earlier pair scores in board order for prefix boards assigned day nine. At 48 both trailing arrays are empty.

```sh
python3 src/conditional48.py --scores examples/residual_scores.json --chip XMC2016 --target-rmse 0.4 --order 1 2 3 4 5 6 7 8 9
python3 src/conditional48.py --calendar examples/conditional48_stm32.json --chip STM32 --target-rmse 0.3 --order 6 3 2 7 4 5 9 1 8 --format json
echo '[3.8,3.1,3.7,3.5,3.4,4.2,3.8,3.2]' | python3 src/conditional48.py --pairs -
```

`gained` and `lost` count discordant hits versus 46 × 7. `estimate_low_pct` and `estimate_high_pct` count intervals wholly below or above the reference. `rmse_pp` and `exceed_pct` refer to the original point for `conditional`, `raw_rank`, `history` and `directional` within the five cells. They refer to the raw eight-pair mean for `pair_*`, a weighted mean for `impute` and its two-date control, and the 46-board mean for `sensitivity`. Individual outputs distinguish the point and interval center and report whether the interval includes the point.

The [initial plan](validation/CONDITIONAL48_PLAN.md) and [additional check](validation/CONDITIONAL48_CHECK.md) were frozen before each evaluation. Earlier evidence informed selection, so these findings are exploratory. Commands refresh the tables using Python 3.12, NumPy and a C++17 compiler for rare sampling. Numbers specify parallel workers.

```sh
export OPENBLAS_NUM_THREADS=1
python3.12 -B src/conditional48_diagnosis.py
python3.12 -B src/conditional48_fit.py 7
python3.12 -B src/conditional48_study.py 4
python3.12 -B src/conditional48_study.py 4 --rare
python3.12 -B src/conditional48_check.py 5
python3.12 -B -m unittest discover -s tests -p test_conditional48.py
```
