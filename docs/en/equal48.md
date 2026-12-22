# Balancing lower and upper misses at 48 boards

[Korean edition](../ko/equal48.md) · [Plan](validation/EQUAL48_PLAN.md) · [Equations](../../METHODS.md) · [Cell counts](../../results/equal48/conditions.csv) · [Team issue #3](https://github.com/Kowntaewook/sram-puf-cli/issues/3)

**At 48 paid boards, equal48 cut the maximum gap from 1.4950 to 1.0000 pp and mean width by 2.71%.** Against lower48 on the same stream 16 assignments it had 4,881 fewer lower misses and 5,192 fewer upper misses. Excess coverage rose by 0.0425 pp. Minimum coverage by stop was 96.1375% overall and 96.4269% in nonempty sparse cells. Cost, point estimates and alerts were unchanged.

The optional compact policy cut mean width by 3.29% and excess coverage by 0.0181 pp. Its maximum gap was 0.9975 pp, with 7,274 more lower misses and 2,986 fewer upper misses than lower48. Both policies reduced mean sparse gaps. The sparse maximum stayed at 0.6536 pp. These are new assignments of previously measured devices.

## Why the earlier maximum reached 1.3550 pp

The reference is the mean across devices of their average mismatch percentages over all 36 pairs of nine readings. A lower miss puts the reference below the interval. An upper miss puts it above. For a cell with N assignments, the gap in percentage points is 100 times the absolute difference between the two counts divided by N. We take the largest of the 592 gaps at 48 paid boards.

The [previous method](lower48.md) held the upper endpoint fixed. On stream 15, `legacy51 / new_47 / 0.2` had 589 upper misses under both risk48 and lower48. Lower misses fell from 60 to 47. This improved coverage by 13 draws yet raised the gap from 1.3225 to 1.3550 pp. The opposite tail dominated `legacy51 / new_50 / 0.5`, where lower misses rose from 441 to 513 against just two upper misses. Both cells had 40,000 unprotected draws and no sparse draws.

The [decomposition](../../results/equal48/mechanism.csv) uses only lower48 misses on the indicated side. Keep the sampled devices and weights fixed and replace short readings with full readings to obtain m₉. For an upper miss, split the shortfall into μ − m₉ and m₉ − m. Reverse signs for a lower miss. The first three numerical distances are conditional means. The last columns count draws where both terms point toward the miss and where each term by itself exceeds the old margin. These counts can overlap.

| Stream | Window / target (pp) | Side | Misses | Sampling (pp) | Short readings (pp) | Margin (pp) | Same direction | Sampling alone | Readings alone |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | new_47 / 0.2 | Upper | 589 | 0.03232 | 0.03265 | 0.05901 | 400 | 90 | 232 |
| 15 | new_50 / 0.5 | Lower | 513 | 0.03077 | 0.04129 | 0.06411 | 395 | 116 | 70 |
| 16 | new_47 / 0.2 | Upper | 641 | 0.03009 | 0.03175 | 0.05676 | 379 | 102 | 260 |
| 16 | new_50 / 0.5 | Lower | 520 | 0.03311 | 0.04835 | 0.07200 | 428 | 89 | 78 |

For `new_47` on stream 15, the two mean errors together reached 0.06497 pp against a mean upper margin of 0.05901 pp. Of the 589 misses, 400 had both errors in the same direction. This helps explain why holding the upper endpoint fixed left the imbalance in place.

## Why 101 sparse cells got worse

A draw is sparse if it includes at most one of the top 5% of devices by full score, rounding the group size up and breaking ties in original order. We include draws without alerts. At 48 paid boards all 296 nonempty sparse cells come from mix57. The [stream 15 comparison](../../results/lower48/conditions.csv) fixes each cell by frame, window and target before reassignment.

- In 49 lower-dominant cells, lower misses rose by 70. The [protected group](../../results/equal48/protection.csv) accounted for 59 without an alert and 11 with an alert.
- In 52 upper-dominant cells, lower misses fell by 76, all protected and without an alert. The upper count stayed fixed throughout. The combined total fell by six even as all 101 gaps grew.
- In 75 cells the dominant side stayed the same, 25 left a tie and one changed direction. The count difference grew by just one in 73 cells and two in 20 cells.

## How to choose a policy

On the same draws, coverage is 100% minus both miss percentages. Above 95%, reducing both counts increases excess coverage. We fixed two policies and their comparisons [before stream 16](https://github.com/Kowntaewook/sram-puf-cli/commit/718a54765ed4c342aba710ab35194acae0588954).

- `equal48` is the default for `--input`. Use it to keep each total miss count at or below lower48.
- `--mode compact` prioritizes width and excess coverage. Its reference for each tail is limit48, with an additional lower-side check against risk48. Compare both options against lower48 on the same assignments.

Both policies use the same four regressions for the two endpoints with and without protection. They use different intercepts. Only the previously active 48-board path changes. Current observations, including variation in short and complete readings, determine the adjustment. Protection starts at a risk score of 0.02 and the alert threshold remains 0.50. Neither the full population ranks nor the reference mean enter prediction.

Stream 15 is development data. Each cell contributes 5,000 draws for fitting and another 5,000 for calibration. All 517,746 sparse draws contribute to both stages. They overlap both blocks. Stream 16 uses new assignments of the same devices and overlapping windows. It tests sensitivity to assignment, with no new hardware or independent device sample.

## Stream 16 on 23,680,000 paired 48-board assignments

The mixed comparison covers legacy51 and mix57, 74 windows per frame, four targets and 40,000 assignments per cell. We count misses once in the paid view. `low_only` and `high_only` change just one endpoint from lower48 to equal48. `compact_low` and `compact_high` do the same for compact. Widths and gaps are in percentage points.

| Method | Lower | Upper | Mean width (pp) | Coverage (%) | Mean gap (pp) | Max gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| limit48 | 121,519 | 137,419 | 0.24743 | 98.9065 | 0.3305 | 1.4725 |
| risk48 | 133,528 | 131,521 | 0.23911 | 98.8807 | 0.2964 | 1.4550 |
| lower48 | 110,717 | 131,521 | 0.23540 | 98.9770 | 0.2796 | 1.4950 |
| low_only | 105,836 | 131,521 | 0.23465 | 98.9976 | 0.2610 | 1.5075 |
| high_only | 110,717 | 126,329 | 0.22976 | 98.9990 | 0.2724 | 1.2925 |
| equal48 | 105,836 | 126,329 | 0.22902 | 99.0196 | 0.2480 | 1.0000 |
| compact_low | 117,991 | 131,521 | 0.23364 | 98.9463 | 0.2614 | 1.5000 |
| compact_high | 110,717 | 128,535 | 0.22942 | 98.9896 | 0.2765 | 1.2925 |
| compact | 117,991 | 128,535 | 0.22766 | 98.9589 | 0.2521 | 0.9975 |

| Policy | Side | Lost | Recovered | Net misses | Rate change (pp) | MC SE (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| equal48 | Lower | 20,312 | 25,193 | -4,881 | -0.02061 | 0.00090 |
| equal48 | Upper | 37,216 | 42,408 | -5,192 | -0.02193 | 0.00119 |
| compact | Lower | 27,702 | 20,428 | 7,274 | 0.03072 | 0.00093 |
| compact | Upper | 38,702 | 41,688 | -2,986 | -0.01261 | 0.00120 |

The [paired comparison](../../results/equal48/losses.csv) counts new misses and recoveries separately against lower48. The Monte Carlo standard errors describe mean rate changes due to assignment. They do not measure uncertainty in a maximum. For the combined miss rate they were 0.00149 pp and 0.00151 pp respectively. Excess coverage above 95% went from 3.9770 pp to 4.0196 pp with equal48 and 3.9589 pp with compact. Compared with limit48, compact still had 3,528 fewer lower misses and 8,884 fewer upper misses. It had 15,537 fewer lower misses than risk48.

Adjusting only the lower side raised the maximum to 1.5075 pp for equal48. Adjusting only the upper side left the 1.2925 pp gap at `new_50`. Combining them brought `new_47` down to 0.7275 pp (38 lower, 329 upper) and `new_50` to 0.8000 pp (323 lower, 3 upper). The worst cell moved to `mix57 / new_37 / 0.2`. There, the lower and upper counts increased from 201 and 436 to 234 and 634. The compact maximum was at `mix57 / records_01_09 / 0.5`.

Of 592 cells, gaps increased in 214 with equal48 and 240 with compact. Both miss counts rose together in 94 and 153 cells respectively. Widths fell in 529 and 548 cells, rising in 63 and 44. Aggregate improvements do not extend to every condition.

### Sparse outcomes and the fixed groups

Sparse width and coverage are weighted by the 516,638 sparse assignments. Mean gaps give equal weight to each of the 296 nonempty cells.

| Method | Sparse lower | Sparse upper | Width (pp) | Coverage (%) | Mean gap (pp) | Max gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| limit48 | 892 | 1,058 | 0.50266 | 99.6226 | 0.1724 | 0.7937 |
| risk48 | 1,064 | 1,004 | 0.49289 | 99.5997 | 0.1566 | 0.7204 |
| lower48 | 1,012 | 1,004 | 0.48050 | 99.6098 | 0.1536 | 0.6536 |
| low_only | 951 | 1,004 | 0.48140 | 99.6216 | 0.1438 | 0.6536 |
| high_only | 1,012 | 936 | 0.45557 | 99.6229 | 0.1574 | 0.6568 |
| equal48 | 951 | 936 | 0.45647 | 99.6348 | 0.1439 | 0.6536 |
| compact_low | 1,077 | 1,004 | 0.48054 | 99.5972 | 0.1465 | 0.6536 |
| compact_high | 1,012 | 1,032 | 0.45356 | 99.6044 | 0.1610 | 0.6536 |
| compact | 1,077 | 1,032 | 0.45361 | 99.5918 | 0.1496 | 0.6536 |

Sparse mean widths fell by 5.00% and 5.60%. With equal48, sparse misses fell by 61 below and 68 above. With compact, they rose by 65 and 28. The maximum dropped in development from 0.6013 to 0.4297 and 0.4811 pp respectively. **Neither strict sparse maximum reduction replicated.** In `mix57 / new_32 / 0.5`, all three policies had 11 lower and 3 upper misses out of 1,224. Each new policy recovered one lower miss and lost one elsewhere. All 11 lower misses were protected without an alert. The [tests](../../tests/test_equal48.py) retain both failed exploratory hypotheses and check the exact tie and turnover separately.

The [fixed sets](../../results/equal48/history.csv) use stream 15 membership. The middle columns show mean absolute gaps. The last two columns count changes against lower48 within the same stream. `lower49` and `upper52` partition `worse101`.

| Fixed set | Stream | lower48 (pp) | equal48 (pp) | Compact (pp) | Better / worse / tied, equal48 | Better / worse / tied, compact |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| worse101 | 15 | 0.2137 | 0.1576 | 0.1735 | 60 / 13 / 28 | 55 / 22 / 24 |
| worse101 | 16 | 0.1669 | 0.1579 | 0.1557 | 42 / 30 / 29 | 42 / 32 / 27 |
| lower49 | 15 | 0.2095 | 0.1631 | 0.1905 | 29 / 9 / 11 | 23 / 14 / 12 |
| lower49 | 16 | 0.1927 | 0.1777 | 0.1850 | 21 / 13 / 15 | 19 / 19 / 11 |
| upper52 | 15 | 0.2176 | 0.1524 | 0.1574 | 31 / 4 / 17 | 32 / 8 / 12 |
| upper52 | 16 | 0.1425 | 0.1393 | 0.1281 | 21 / 17 / 14 | 23 / 13 / 16 |
| other195 | 15 | 0.1412 | 0.1219 | 0.1320 | 81 / 51 / 63 | 73 / 55 / 67 |
| other195 | 16 | 0.1468 | 0.1366 | 0.1464 | 80 / 54 / 61 | 70 / 66 / 59 |

When comparing the two old methods, 33 of the 101 cells also worsened on stream 14 and 40 on stream 16. Selection for earlier deterioration alone can exaggerate apparent recovery. On the fresh assignments equal48 improved 42 of the 101 and worsened 30. Outside the fixed set it improved 80 and worsened 54. Across all 296 the counts were 122 better, 84 worse and 90 tied. For compact they were 112, 98 and 86.

## Coverage, alerts and cost

The three pilot boards determine the stop. Paid counts also include boards reserved for complete readings. For each reachable event we draw 40,000 schedules. Ordinary stopping uses 20,000 per cell. Sparse counts cover mixed frames, excluding empty subsets from minima. Bounds are one-sided Wilson limits with the existing Bonferroni adjustment for each frame and method, applied separately to conditional, sparse and ordinary results. Each cell shows equal48 then compact. A single value means the displayed values agree.

| View | Boards | Cells | Min (%) | Bound (%) | Sparse cells | Sparse min (%) | Sparse bound (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stops | 24 | 604 | 96.1375 | 95.8312 | 596 | 96.4269 | 95.9685 |
| stops | 36 | 593 | 97.0700 | 96.8198 | 593 | 97.2097 | 96.5744 |
| stops | 48 | 592 | 97.8300 / 97.6600 | 97.5174 / 97.3365 | 296 | 98.7115 / 98.5994 | 96.8505 |
| paid | 24 | 302 | 96.1375 | 95.8312 | 298 | 97.2922 | 96.9570 |
| paid | 30 | 151 | 96.3675 | 96.0697 | 149 | 96.4269 | 95.9685 |
| paid | 36 | 595 | 96.6375 | 96.3501 | 593 | 96.6325 | 96.0627 |
| paid | 48 | 592 | 97.8300 / 97.6600 | 97.5174 / 97.3365 | 296 | 98.7115 / 98.5994 | 96.8505 |

All 1,789 reachable stop cells and 1,640 reachable paid cells passed. The 1,485 and 1,336 nonempty sparse subsets also passed. The minimum across 752 ordinary cells was 96.0050%, with a 95.6445% bound. In the 596 ordinary mixed cells, width fell by 0.58% under equal48 and 0.68% under compact.

At 48 paid boards, mean cell RMSE stayed at 0.13090 pp and mean absolute bias at 0.00051 pp. The same [267,064 alerts](../../results/equal48/detector.csv) included 174,820 true positives. Recall stayed at 33.84% and precision at 65.46%. The 48-board ceiling held throughout. The table compares ordinary raw-phase readings to 315. Savings refer to reading counts and exclude board purchase and labor costs.

| Frame | Mean boards | Mean readings | Saved vs 315 (%) |
| --- | ---: | ---: | ---: |
| legacy51 | 34.96 | 275.89 | 12.42 |
| mix57 | 34.91 | 275.74 | 12.46 |
| mix66 | 28.50 | 256.50 | 18.57 |
| m3 | 28.50 | 256.50 | 18.57 |

## Reproduce the comparison

Run the following from the repository root using only the Python standard library. `--method` selects rows in stored results. The default for an actual measurement is equal48. Add `--mode compact` to the same `--input` command to switch policies.

```sh
python3 src/equal48.py --view mechanism --repeat 15 --subset new_47
python3 src/equal48.py --view mechanism --repeat 15 --subset worse101
python3 src/equal48.py --view changes --repeat 16 --source mixed --group paid --stop 48
python3 src/equal48.py --view balance --repeat 16 --subset all --group all
python3 src/equal48.py --view losses --repeat 16 --subset all
python3 src/equal48.py --view history --repeat 16 --subset worse101
python3 src/equal48.py --view sparse --repeat 16 --source all --group stops --method equal48
python3 src/equal48.py --view detector --repeat 16 --source all --boards 48
```

This check selects the 101 cells from the previous original table, sums each tail on stream 16 and prints the maximum gap. The last lines give the numbers of narrower gaps, wider gaps and ties in each set.

```sh
python3 - <<'PY'
import csv

def load(path, repeat):
    with open(path, newline="") as f:
        return {(r["source"], r["scenario"], r["target"]): r
                for r in csv.DictReader(f) if r["repeat"] == repeat}

def gap(r, name):
    key = name + "_sparse_"
    return 100 * abs(int(r[key + "low"]) - int(r[key + "high"])) / int(r["sparse"])

past = load("results/lower48/conditions.csv", "15")
now = load("results/equal48/conditions.csv", "16")
affected = {k for k, r in past.items() if int(r["sparse"]) and gap(r, "lower48") > gap(r, "risk48")}
other = {k for k in now if int(now[k]["sparse"])} - affected
assert (len(affected), len(other), len(now)) == (101, 195, 592)
for name in ("limit48", "risk48", "lower48", "equal48", "compact"):
    print(name, *(sum(int(r[name + "_" + side]) for r in now.values()) for side in ("low", "high")),
          max(float(r[name + "_gap_pp"]) for r in now.values()))
for keys in (affected, other):
    for name in ("equal48", "compact"):
        changes = [gap(now[k], name) - gap(now[k], "lower48") for k in keys]
        print(len(keys), name, sum(x < 0 for x in changes), sum(x > 0 for x in changes), changes.count(0))
PY
```

Batch reproduction uses the [Python 3.12 dependencies](../../requirements-within48.txt). Fitting, checking measured schedules and regenerating assignments require the source matrices. We ran those three commands with `--cache`. Use a new file path for `refit.json`. The refit matched the frozen file byte for byte. On 316 measured schedules the maximum discrepancy across both policies in estimates and endpoints between scalar and batch code was 1.78 × 10⁻¹⁵ pp. Protection and alerts agreed. The final audit and tests use the published tables.

```sh
shasum -a 256 -c validation/equal48.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 src/equal48_fit.py --workers 3 --output refit.json
cmp validation/equal48.json refit.json
python3 src/equal48_livecheck.py
python3 src/equal48_batch.py --workers 9
python3 src/equal48_audit.py
python3 -m unittest discover -s tests -p 'test_equal48.py'
```
