# Minimizing measurement cost while preserving estimation accuracy

[Experiment reports](README.md) · [Korean edition](../ko/efficiency.md)

At a 0.4 pp target, the selected STM32 design independently assigns three dates to each of 30 boards. On XMC2016 it stops each board at its last assigned reboot. Estimated savings under the base prices are ₩570,411 and ₩6,771. The STM32 reference acquires 48 boards but uses the existing adaptive estimator.

[Validation plan](validation/EFFICIENCY_PLAN.md) · [Candidate lock](https://github.com/Kowntaewook/sram-puf-cli/commit/82a820a824ed04bc9c42a4510b7c855139db3a10) · [Design screen](../../results/efficiency/screen.csv) · [Selection](../../results/efficiency/selection.csv) · [Costs](../../results/efficiency/validation.csv) · [Accuracy](../../results/efficiency/accuracy.csv)

## Accuracy constraints

We retained the [previous study](residual.md)'s seven original panels, four targets (0.2–0.5 pp in 0.1 pp increments) and full nine-position mean. The existing rule analyzes three records per board and checks standard error at 24, 36 and 48 boards. Candidates had to preserve both RMSE and the proportion of absolute errors above target.

- [Development replication](../../results/efficiency/development.csv) matched the original stop counts and both metrics on 20,000 trials per cell under seed 20270218.
- After freezing selection, use seeds 20270225 and 20270226 with 50,000 trials each. Test three rules and the variant without additional first-position gain under both fixed XMC2015 and family holdout training. Each of the four comparisons must pass in both runs.
- The table uses all three rules with XMC2015 training. Pool squared errors before taking the root. Average rates and expected costs across the equal-size runs. Round KRW for display.

| Panel and design | Mean reads | Mean RMSE (pp) | Exceedance (%) | Expected cost |
|---|---:|---:|---:|---:|
| STM32 adaptive, 48 acquired | 144 | 0.283211 | 15.579 | ₩1,620,273 |
| STM32 30 × 3 | 90 | 0.269602 | 13.924 | ₩1,049,862 |
| XMC2016 adaptive through cycle 101 | 3,296.89 | 0.138443 | 1.968 | ₩1,349,441 |
| XMC2016 through final assignment | 2,691.59 | 0.138443 | 1.968 | ₩1,342,670 |
| TalTech P6 through cycle 10 | 240 | 0.047165 | 0 | Unpriced |
| TalTech P6 through final assignment | 204.00 | 0.047165 | 0 | Unpriced |

### What the 35.20% STM32 saving covers

The nine calendar dates are fixed. By the time the first 24 scores are available on the last date, earlier records must already exist for the next block. The reference therefore acquires 48 boards and 144 recordings, then uses 27.12 boards on average. In the alternative, randomly select 30 boards and independently draw three distinct dates per board. Equally weight the 30 within-board means over three pairs. Omit the correction designed for balanced assignments.

| Reference | Cost | Compared with 30 boards |
|---|---:|---|
| 48 boards, 144 reads, adaptive estimate | ₩1,620,273 | Saves ₩570,411 and improves both metrics |
| Same estimate with some day-nine reads skipped | ₩1,618,081 | Saves about ₩568,219 |
| Pay only for 27.12 boards used on average | ₩958,481 | 30 boards cost about ₩91,381 more |
| Use all 48 records in estimation | ₩1,620,273 | 30 boards are less accurate |

The post-selection [full 48-board control](../../results/efficiency/all48.csv) uses all available boards. The balanced raw mean gives RMSE 0.171571 pp and exceedance 1.857%. The 30-board option cannot match this. If all 48 are already recorded, using all of them is more accurate at this target.

### Why 18.36% less XMC runtime saves only 0.50% overall

The mean board count stays at 32.64 and purchase costs remain fixed. A board assigned to cycles 2, 39 and 64 runs through cycle 64, skipping 65–101. Both arms share exactly the same three records, stopping checks, corrections and estimates. This is a replay.

Sum the last requested indices on all used boards in each trial. Recompute setup days in board order on one rig without splitting a board across days. Mean runtime falls from 17.92 to 14.63 hours, saving about 3.29 hours. Savings depend on permission to omit later cycles and on those omissions leaving later boards unaffected.

TalTech uses positions 2–10. Stopping at the last requested position saves about 15% of reads on P6. The five configurations share chips. Do not sum their savings. Prices and processing times remain unspecified.

## Search and validation

We retained the [cost inputs](../../cost_inputs.json) and [price sources](cost.md). Sum purchases beyond owned stock, setup and read labor, equipment and overhead per trial, round up to KRW, then average. No hardware was purchased or measured.

1. Screen 521 fixed designs for each of STM32 and XMC2016 with 2–9 reads per board and ≤144 analyzed records, covering shared, independent and pair-balanced schedules. Add three alternative adaptive thresholds and a read-skipping option preserving the original estimate. Score every candidate at the original target.
2. Compute fixed-design RMSE from board, position and interaction variances. Use `no_first` for XMC. Reject candidates above the lowest of four development references. Even XMC's best fixed RMSE was 0.277388 pp, eliminating all fixed designs.
3. Pair the remaining trials by board order. Use the delta method on squared errors for RMSE-difference SE and discordant events for exceedance-difference SE. Require candidate minus reference plus two SEs ≤ 10⁻¹² for both metrics.
4. Freeze the least expensive passing design per scenario. If either validation assignment fails, fall back to prespecified read skipping. All selected plans passed. Mandatory preservation of 101 cycles eliminates XMC savings.

At the main target, 29 × 3 independent had theoretical RMSE 0.276588 pp but upper differences of +0.00096 and +1.12721 pp in development. The 30 × 3 plan passed at −0.00651 and −0.11099 pp.

| STM32 at 0.4 pp | RMSE before → after (pp) | Exceedance before → after (%) | SE of RMSE change (pp) | SE of exceedance change (pp) |
|---|---:|---:|---:|---:|
| 20270225 | 0.282174 → 0.269513 | 15.310 → 13.852 | 0.000791 | 0.169287 |
| 20270226 | 0.284244 → 0.269691 | 15.848 → 13.996 | 0.000794 | 0.171359 |

These are reassignments of the same public chips. Even when training excluded a family, selection used its development results. The two runs use different seeds but candidates share board orders and some random draws. Candidate counts are dependent. The two-SE rule offers no familywise guarantee.

## Sensitivity to target and price

| Target (pp) | STM32 plan | STM32 saving | XMC2016 saving |
|---:|---|---:|---:|
| 0.5 | 26 × 5 independent | 42.02% | 0.36% |
| 0.4 | 30 × 3 independent | 35.20% | 0.50% |
| 0.3 | 44 × 3 independent | 7.82% | 0.61% |
| 0.2 | Skip unused day-nine reads | About 0.00008% | 0.71% |

At 0.2 pp STM32 almost always uses all 48 boards, saving about ₩1. XMC2016 selected truncation at the last assignment for all targets.

| Scenario at 0.4 pp | STM32 plan | STM32 saving | XMC2016 saving |
|---|---|---:|---:|
| Buy sequentially as needed | 30 × 3 | 35.20% | 0.50% |
| 84 boards owned | 32 × 2 | 17.43% | 19.97% |
| At least 48 boards prepaid | 32 × 2 | 1.55% | 0.34% |
| Equipment at ₩10,000/hour | 32 × 2 | 36.70% | 2.60% |
| Retain all 101 XMC records | 30 × 3 | 35.20% | 0% |

Prepaid quantities can exceed usage. Using 32 boards can require payment for 48. The minimum is conditional on the candidate set, prices and screening rule.

## CLI and replication

Defaults are 0.4 pp, fixed training, all three corrections and base prices. `--view split` separates validation runs. `--view screen` shows the development search. JSON and CSV include detailed columns.

```sh
python3 src/efficiency.py
python3 src/efficiency.py --chip STM32 --view split
python3 src/efficiency.py --chip XMC2016 --scenario owned --format json
python3 src/efficiency.py --chip STM32 --scenario prepaid48 --target-rmse 0.4
python3 src/efficiency.py --chip all --lane holdout --method without_first_gain
python3 src/efficiency.py --chip STM32 --view screen --format csv
python3 src/efficiency.py --chip STM32 --view schedule --seed 42
python3 src/efficiency.py --chip XMC2016 --view schedule --seed 42
```

Assign real boards randomly without replacement to the anonymous slots. STM32 `positions` index the nine [recording dates](../../data/audit.json). For XMC and TalTech they index reboots. `run_through` gives the last executed reboot. Plan 48 adaptive slots and drop unused later blocks after stopping at 24 or 36. STM32 `day9_if_needed` requires earlier records upfront. The `order` array supplies the assignment for the [individual estimation command](residual.md).

The reporting CLI uses Python 3.12's standard library. The commands below rewrite development, validation and post-hoc control tables. The validation run checks the frozen selection hash first. Worker counts are adjustable.

```sh
python3 src/efficiency_study.py develop 4
python3 src/efficiency_study.py validate 4
python3 src/efficiency_control.py
python3 -m unittest discover -s tests
```
