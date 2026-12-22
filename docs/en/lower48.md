# Reducing lower misses with a fixed upper endpoint at 48 boards

[Korean edition](../ko/lower48.md) · [Evaluation plan](validation/LOWER48_PLAN.md) · [Equations](../../METHODS.md) · [Per-cell CSV](../../results/lower48/conditions.csv) · [Team issue #2](https://github.com/Kowntaewook/sram-puf-cli/issues/2)

**On fresh assignments lower48 reduced lower misses by 16.89% and mean width by 1.55% at 48 paid boards.** It kept every risk48 upper endpoint, the estimates, costs and alerts. Sparse mean width fell by 2.52%. Minimum coverage across stopping decisions was 96.21% overall and 96.43% in nonempty sparse cells.

Among the 97 previously worse sparse cells, the gap shrank in 41, grew in 35 and tied in 21. Mean coverage at 48 boards rose by 0.0950 pp and the largest overall gap rose from 1.3225 to 1.3550 pp. This study reassigns existing devices. New hardware remains untested.

## Why lower misses rose by 11,659

The reference is the average over all boards of their mean bit mismatch rates from the 36 pairs of nine readings. A lower miss means the reported lower endpoint lies above that reference. An upper miss means the upper endpoint lies below it. The gap is the absolute difference of the two miss rates within a cell.

In the [stream 14 replay](risk48.md), risk48 lost 24,974 previously covered draws on the lower side and recovered 13,315 relative to limit48. On the 24,974 losses, board selection put the estimate an average 0.06659 pp above the reference. Shorter readings added 0.24557 pp with the same boards and weights. The combined 0.31216 pp exceeded the new mean lower margin of 0.30627 pp, down from 0.31865 pp. Both errors pointed upward in 18,571 draws. These means apply only to the selected losses.

Protection begins at a measured risk score of 0.02 and alerts begin at 0.50. `quiet` denotes protected draws without an alert. The [band breakdown](../../results/lower48/protection.csv) compares risk48 with limit48 in stream 14 and lower48 with risk48 in stream 15. Negative counts indicate fewer lower misses.

| Band | New lower losses (14) | Recoveries (14) | Net (14) | Net (15, new method) | Sparse net (15, new method) |
| --- | ---: | ---: | ---: | ---: | ---: |
| unprotected | 21,407 | 9,222 | 12,185 | -14,987 | 0 |
| quiet | 3,552 | 4,068 | -516 | -7,599 | -105 |
| alert | 15 | 25 | -10 | 79 | 18 |

Unprotected draws accounted for the increase overall. In sparse draws, risk48 instead added 178 lower misses in the protected group without alerts. Restoring only the 0.15 standard-error minimum of limit48 would cover 758 of the 24,974 new losses. The remaining cases require more than restoring that minimum.

## Why 97 sparse gaps widened

A draw is sparse when it includes at most one of the top 5% of boards by complete score, rounding the count up with stable ties. This label is used in training and evaluation only. We kept draws without alerts. At 48 boards, only mix57 produced nonempty sparse subsets.

- In stream 14, 61 of the 97 had more lower misses and 36 had more upper misses after risk48. Of the increases of 116 lower and 58 upper misses, the protected group without alerts contributed +113 and +78. Other bands offset part of the upper increase.
- Changing only the lower endpoint widened 70 gaps. Changing only the upper endpoint widened 46. The two sets overlap in 22 cells. In 3 more, the combined change widened the gap even though neither substitution did so alone.
- The dominant side stayed the same in 64 cells, 25 moved away from ties and 8 switched sides. In 54 cells the absolute count difference grew by one and in 23 it grew by two. This sensitivity matters when selecting cells from one run.

## How the lower adjustment works

At the previously active 48-board step, compare each short reading to the average of fully measured boards in its group. Weight those differences by measured noise and sampling weights. When the group has fewer than two full readings, omit that contrast. The model uses the resulting measurements and the existing interval to choose the lower margin. The floor, upper endpoint, alert decision and sampling schedule are fixed. No board rank, hidden reading or historical cell label is supplied to the estimator.

Stream 14 supplies the first 5,000 draws per cell and a separate term for all 516,446 sparse draws. The terms overlap. We fixed the [model and plan](../../validation/lower48.sha256) at `135e2db` before scoring stream 15 and made no subsequent parameter changes. The fresh comparison uses 74 overlapping windows for each of two frames, four targets and 40,000 draws per cell, for 23,680,000 paired assignments in 592 cells. We count misses only in the paid view to avoid counting the same event twice.

## Matched results on stream 15

`restore` returns to the limit48 lower endpoint while keeping the risk48 upper endpoint. `quiet_restore` restricts that substitution to protected draws without alerts and `free_restore` to unprotected draws. `reduced` refits the adjustment without the new group contrasts. The first table gives each cell the same weight.

| Method | Lower | Upper | Mean width (pp) | Coverage (%) | Mean gap (pp) | Max gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| limit48 | 121,690 | 137,011 | 0.24742 | 98.9075 | 0.3278 | 1.3725 |
| risk48 | 133,254 | 130,835 | 0.23911 | 98.8848 | 0.2982 | 1.3225 |
| restore | 121,690 | 130,835 | 0.23996 | 98.9336 | 0.3124 | 1.3250 |
| quiet_restore | 133,751 | 130,835 | 0.23838 | 98.8827 | 0.3031 | 1.3775 |
| free_restore | 121,193 | 130,835 | 0.24081 | 98.9357 | 0.3084 | 1.3250 |
| reduced | 111,596 | 130,835 | 0.23651 | 98.9762 | 0.2855 | 1.3750 |
| lower48 | 110,747 | 130,835 | 0.23540 | 98.9798 | 0.2789 | 1.3550 |

[Matched counts](../../results/lower48/losses.csv) show 41,593 recoveries and 19,086 new losses. The lower miss rate fell by 0.09505 pp with a paired Monte Carlo standard error of 0.00104 pp. This describes assignment variation in the mean rate. It does not quantify the uncertainty of the largest gap. Keeping the upper endpoint fixed preserved the gain of 6,176 upper misses over limit48. It also increased overcoverage from 3.8848 to 3.9798 pp.

Width fell in 580 cells and increased in 12. Lower misses increased in 57. No cell increased both. The largest overall gap was in legacy51 `new_47` at 0.2 pp. Lower misses declined from 60 to 47 while upper misses stayed at 589. This is how a lower miss reduction can widen the gap.

### Sparse draws and fixed groups

Width and coverage below weight 517,746 sparse draws equally. Mean and maximum gaps are computed across 296 nonempty cells.

| Method | Sparse lower | Sparse upper | Width (pp) | Coverage (%) | Mean gap (pp) | Max gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| limit48 | 948 | 1,137 | 0.50238 | 99.5973 | 0.1957 | 0.8765 |
| risk48 | 1,102 | 1,052 | 0.49275 | 99.5840 | 0.1719 | 0.9562 |
| restore | 948 | 1,052 | 0.48224 | 99.6137 | 0.1745 | 0.9562 |
| quiet_restore | 954 | 1,052 | 0.48587 | 99.6126 | 0.1755 | 0.9562 |
| free_restore | 1,102 | 1,052 | 0.49279 | 99.5840 | 0.1719 | 0.9562 |
| reduced | 1,012 | 1,052 | 0.48083 | 99.6013 | 0.1661 | 0.7171 |
| lower48 | 1,015 | 1,052 | 0.48035 | 99.6008 | 0.1659 | 0.6013 |

The full model had 849 fewer lower misses overall than `reduced`, but 3 more on sparse draws and 67 more than `restore` on that subset. There were 105 fewer sparse lower misses without an alert in the protected band and 18 more with alerts. The previous worst sparse cell, `drop_02` at 0.5 pp, had 12 lower misses before and 7 after with zero upper misses in 1,255 draws. The new maximum occurred at `new_14` at 0.3 pp, with 3 lower and 13 upper misses in 1,663 draws.

The [historical groups](../../results/lower48/history.csv) are fixed by frame, window and target in stream 14. Method columns show mean absolute gaps. The last three columns compare lower48 to risk48 on the same stream. `lower61` and `upper36` partition `worse97` by the previously dominant side.

| Fixed set | Stream | limit48 (pp) | risk48 (pp) | lower48 (pp) | Better | Worse | Equal |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| worse97 | 14 | 0.1189 | 0.2223 | 0.1749 | 53 | 18 | 26 |
| worse97 | 15 | 0.1703 | 0.1795 | 0.1668 | 41 | 35 | 21 |
| lower61 | 14 | 0.1148 | 0.2180 | 0.1491 | 39 | 6 | 16 |
| lower61 | 15 | 0.1527 | 0.1793 | 0.1653 | 22 | 23 | 16 |
| upper36 | 14 | 0.1258 | 0.2298 | 0.2185 | 14 | 12 | 10 |
| upper36 | 15 | 0.2001 | 0.1798 | 0.1693 | 19 | 12 | 5 |
| other199 | 14 | 0.2226 | 0.1383 | 0.1430 | 48 | 78 | 73 |
| other199 | 15 | 0.2080 | 0.1682 | 0.1655 | 70 | 66 | 63 |

With the original pair of methods, only 42 of the 97 still had a larger gap under risk48 than under limit48 in stream 15. Some apparent recovery follows from selecting extreme results on stream 14. The direct comparison with risk48 gives 35 worse cells within the 97 and 66 outside. Of the 101 larger gaps, 73 grew by a single event. The fresh results cannot establish persistent improvement for particular windows.

## Coverage, alerts and cost

Pilot readings determine the stopping decision. The paid count includes full measurements required by the target. We used 40,000 draws per reachable decision or paid event and 20,000 per natural condition. Sparse results cover mixed frames and exclude empty cells from minimum rates. Bounds are one-sided Wilson lower limits with the existing Bonferroni families by frame and method, separately for conditional, sparse and natural results.

| View | Boards | Cells | Min (%) | Bound (%) | Sparse cells | Sparse min (%) | Sparse bound (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stops | 24 | 604 | 96.2100 | 95.9063 | 596 | 96.4281 | 95.9707 |
| stops | 36 | 593 | 97.2650 | 97.0227 | 593 | 97.4026 | 96.7804 |
| stops | 48 | 592 | 98.1075 | 97.8137 | 296 | 98.7856 | 97.0046 |
| paid | 24 | 302 | 96.2100 | 95.9063 | 298 | 97.4067 | 97.0778 |
| paid | 30 | 151 | 96.4325 | 96.1371 | 149 | 96.4281 | 95.9707 |
| paid | 36 | 595 | 96.3550 | 96.0567 | 593 | 96.2270 | 95.6239 |
| paid | 48 | 592 | 98.1075 | 97.8137 | 296 | 98.7856 | 97.0046 |

Mean width fell by 0.29% over 1,632 mixed paid conditions and by 0.25% over 596 mixed natural conditions. The minimum over all 752 natural conditions was 96.18%, with an adjusted lower bound of 95.83%. The maximum paid count was 48. Both methods had mean RMSE of 0.13091 pp and mean absolute bias of 0.00052 pp at that count. The [detector](../../results/lower48/detector.csv) retained the same 175,315 true positives among 266,902 alerts, with 33.86% recall and 65.69% precision.

The raw phase uses ordinary assignments. Savings compare counts to the existing 315-reading benchmark. Hardware and labor prices are excluded.

| Frame | Mean boards | Mean readings | Saved vs 315 (%) |
| --- | ---: | ---: | ---: |
| legacy51 | 34.96 | 275.88 | 12.42 |
| mix57 | 34.92 | 275.75 | 12.46 |
| mix66 | 28.50 | 256.50 | 18.57 |
| m3 | 28.50 | 256.50 | 18.57 |

## Reproduction

Run from the repository root with the Python standard library. Successive commands show the historical losses, the fixed cohort, widths, tail counts, gap changes, sparse coverage and alerts.

```sh
python3 src/lower48.py --view losses --repeat 14 --subset all
python3 src/lower48.py --view mechanism --repeat 14 --subset worse97
python3 src/lower48.py --view changes --repeat 15 --source mixed --group paid --stop 48
python3 src/lower48.py --view balance --repeat 15 --subset all --group all
python3 src/lower48.py --view history --repeat 15 --subset worse97
python3 src/lower48.py --view sparse --repeat 15 --source all --group stops --method lower48
python3 src/lower48.py --view detector --repeat 15 --source all --boards 48
```

This separate check reconstructs group membership from the original file, then recomputes the totals and counts of smaller, larger and unchanged gaps.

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

past = load("results/risk48/conditions.csv", "14")
now = load("results/lower48/conditions.csv", "15")
affected = {k for k, r in past.items() if int(r["sparse"]) and gap(r, "risk48") > gap(r, "limit48")}
assert len(affected) == 97 and len(now) == 592
for name in ("limit48", "risk48", "lower48"):
    print(name, *(sum(int(r[name + "_" + side]) for r in now.values()) for side in ("low", "high")))
for keys in (affected, {k for k in now if int(now[k]["sparse"])} - affected):
    changes = [gap(now[k], "lower48") - gap(now[k], "risk48") for k in keys]
    print(len(keys), sum(x < 0 for x in changes), sum(x > 0 for x in changes), changes.count(0))
PY
```

For the full batch use the [Python 3.12 environment](../../requirements-within48.txt). The fit, schedule check and batch commands need the original matrices. We used `--cache` on these three commands. Choose a new output path for `refit.json`. The fitted coefficients reproduced byte for byte. On 316 measured schedules the CLI and batch agreed on protection and alerts and differed by at most 1.78 × 10⁻¹⁵ pp on estimates and endpoints. The audit and tests use the published tables.

```sh
shasum -a 256 -c validation/lower48.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 src/lower48_fit.py --workers 3 --output refit.json
cmp validation/lower48.json refit.json
python3 src/lower48_livecheck.py
python3 src/lower48_batch.py --workers 9
python3 src/lower48_audit.py
python3 -m unittest discover -s tests -p 'test_lower48.py'
```
