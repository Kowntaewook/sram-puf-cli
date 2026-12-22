# Adjusting both interval margins using observed sparse-sample risk

[Korean edition](../ko/risk48.md) · [Evaluation plan](validation/RISK48_PLAN.md) · [Equations](../../METHODS.md) · [Per-cell CSV](../../results/risk48/conditions.csv) · [Team issue #1](https://github.com/Kowntaewook/sram-puf-cli/issues/1)

**On fresh assignments, risk48 reduced upper misses by 4.47% and the largest sparse gap by 7.44% compared with limit48.** At 48 paid boards the mean interval narrowed by 3.36% overall and 1.94% in sparse draws. Minimum observed coverage across stopping decisions was 96.1875% overall and 96.4705% in nonempty sparse cells. Cost, RMSE and alert decisions were unchanged.

Upper misses fell by 6,150 while lower misses rose by 11,659. Of 296 sparse cells, 97 had a larger gap. The evaluation reassigns existing devices. Performance on new hardware remains unverified.

## What counts as a miss?

For each board, take the mean bit mismatch rate of the 36 pairs from nine readings. The mean across the complete set of boards is the reference. A reference below the interval is a lower miss. One above it is an upper miss. Within each cell the gap is the absolute difference between the two miss rates. We take the maximum **after** computing that difference per cell.

A draw is sparse if it includes at most one of the top 5% of boards by complete score. Round the number of top boards up and break ties in the original order. We use the label for training and scoring, including draws without alerts. At prediction time the procedure uses only measurements available in the current schedule. It receives no complete ranking, window name or manufacturer.

## Why did the previous method miss more on the upper side?

We replayed stream 13 and matched the [previous results](limit48.md). First we lowered the upper minimum in within48 from 0.25 to 0.10 standard errors. We then replaced the upper formulas for unprotected and protected draws in turn to obtain limit48. The [contributions](../../results/risk48/mechanism.csv) depend on that order.

| Frame | Upper minimum | Unprotected formula | Protected formula | Net upper misses |
| --- | ---: | ---: | ---: | ---: |
| legacy51 | 1,495 | 7,983 | 0 | 9,478 |
| mix57 | 3,135 | 14,274 | 127 | 17,536 |
| all | 4,630 | 22,257 | 127 | 27,014 |

The unprotected formula contributed 22,257 of the 27,014 extra upper misses in this sequence. Only 149 of the net increase occurred on sparse draws. Among the 37,573 newly missed draws, the average shortfall was 0.04309 pp from board selection plus 0.16902 pp from shorter readings at fixed weights. Their average upper margin fell from 0.22179 to 0.20419 pp. These are means conditional on a new miss. There were also 10,559 recoveries. On replay, risk48 recovered 13,590 of the 37,573 losses.

In the previous worst sparse cell, mix57 `new_43` at 0.4 pp, 1,414 draws went from 1 lower and 11 upper misses to 0 and 12. The count of misses stayed the same while the gap grew from 0.7072 to 0.8487 pp. The new assignment below has a different denominator.

## How risk changes the margins

Only the active 48-board path changes. The original risk score and observed variation drive separate adjustments for each side. The lower side keeps 57% of the original floor where it applies. A score below 0.02 leaves the draw unprotected. From 0.02 up to 0.50 the draw is protected without an alert. At or above 0.50 it is protected with an alert. Changes in the table average the increase in room on each side across **all** assignments in the band. The last two columns count only sparse assignments.

We used all 74 windows per frame. The first 5,000 paid draws per cell from stream 13 supplied 2,960,000 draws for the overall fit. All 517,828 sparse draws supplied an additional loss term, overlapping the first set. We also inspected stream 12 during development. We froze the [model and evaluation plan](../../validation/risk48.sha256) at `c2989bc` before scoring stream 14. No parameters were updated after that run.

| Risk band | All draws | Mean score | Mean lower Δ (pp) | Mean upper Δ (pp) | Net upper | Sparse upper before | Sparse upper after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| unprotected | 21,533,377 | 0.00053 | -0.00187 | -0.00608 | -6,567 | 294 | 203 |
| quiet | 1,880,166 | 0.13109 | 0.00921 | -0.02300 | 475 | 376 | 505 |
| alert | 266,457 | 0.71339 | 0.01066 | -0.01059 | -58 | 481 | 402 |
| all | 23,680,000 | 0.01892 | -0.00085 | -0.00747 | -6,150 | 1,151 | 1,110 |

On stream 14 the unprotected band accounted for 6,567 fewer upper misses and 12,185 more lower misses. In the protected band without alerts, overall upper misses increased by 475 and sparse upper misses increased by 129. Sparse lower misses in this band increased from 962 to 1,140 even though the band gained room on average. The full-band mean does not describe its sparse tail. In that band total sparse misses rose by 307. Across all bands they rose by 136.

## Paired comparison on stream 14

The 48-board comparison covers two frames, 74 windows and four targets, with 40,000 draws in each of 592 cells. We count the 23,680,000 paid draws once. Decision and paid views can represent the same events. The sparse subset at this size was observed only in mix57. Means of gaps give each nonempty cell equal weight. Pooled rates weight draws equally.

| Subset | Method | Lower misses | Upper misses | Mean gap (pp) | Max gap (pp) | Pooled coverage (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| all | within48 | 135,712 | 110,608 | 0.3681 | 3.3525 | 98.9598 |
| all | limit48 | 122,045 | 137,545 | 0.3246 | 1.4075 | 98.9038 |
| all | score_only | 134,682 | 132,116 | 0.3324 | 1.3750 | 98.8733 |
| all | risk48 | 133,704 | 131,395 | 0.2939 | 1.3450 | 98.8805 |
| sparse | within48 | 1,031 | 988 | 0.1754 | 0.8408 | 99.6091 |
| sparse | limit48 | 982 | 1,151 | 0.1886 | 0.8741 | 99.5870 |
| sparse | score_only | 1,181 | 1,139 | 0.1964 | 0.8374 | 99.5508 |
| sparse | risk48 | 1,159 | 1,110 | 0.1658 | 0.8091 | 99.5607 |

| Frame | New upper losses | Recovered upper | Net upper | Net lower | Wider cells |
| --- | ---: | ---: | ---: | ---: | ---: |
| legacy51 | 8,569 | 12,867 | -4,298 | 4,751 | 78 |
| mix57 | 12,609 | 14,461 | -1,852 | 6,908 | 64 |
| all | 21,178 | 27,328 | -6,150 | 11,659 | 142 |

In the [paired counts](../../results/risk48/losses.csv) we traded 21,178 new upper losses for 27,328 recoveries. Lower misses increased by 24,974 new losses minus 13,315 recoveries. There were 5,509 more misses in total. Upper misses rose in 178 cells and lower misses rose in 468. The upper rate changed by −0.02597 pp, the lower rate by +0.04924 pp and coverage by −0.02326 pp. Paired Monte Carlo standard errors are 0.00093, 0.00083 and 0.00124 pp respectively. They describe assignment noise for these means only.

Of the 296 sparse cells, 128 gaps shrank, 97 grew and 71 were unchanged. The mean gap for the [historical 225](../../results/risk48/history.csv) fell from 0.1987 to 0.1680 pp. In the other 71 it rose from 0.1569 to 0.1591 pp. The following rows track the previous worst cell and the worst cell for each method on stream 14. All are from mix57.

| Window | Target (pp) | Sparse draws | Old L / H | New L / H | Old gap (pp) | New gap (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| new_43 | 0.4 | 1,426 | 1 / 2 | 3 / 2 | 0.0701 | 0.0701 |
| new_24 | 0.3 | 1,716 | 0 / 15 | 2 / 12 | 0.8741 | 0.5828 |
| new_31 | 0.5 | 1,236 | 9 / 1 | 12 / 2 | 0.6472 | 0.8091 |

The largest gap switched from upper-heavy `new_24` to lower-heavy `new_31`. One miss among 1,236 changes the gap by 0.0809 pp, more than the observed difference of 0.0651 pp between the maxima. On development stream 13 the maximum fell from 0.8487 to 0.6109 pp. The smaller reduction on fresh assignments calls for replication. The paired standard errors above do not apply to maxima.

## Width and controls

`floor_only` changes just the upper minimum of within48. `lower_only` and `upper_only` each change one endpoint of limit48. `score_only` refits the four new adjustments using the intercept and risk terms. Its starting interval and scaling still use the original measured features. Each of the 592 cells has equal weight.

| Method | Mean width (pp) | Coverage (%) | Minimum (%) | Cells ≥99% | Sparse minimum (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| within48 | 0.25537 | 98.9598 | 96.5975 | 273 | 98.6624 |
| floor_only | 0.24826 | 98.9402 | 96.5975 | 263 | 98.6624 |
| limit48 | 0.24740 | 98.9038 | 98.1225 | 203 | 98.7159 |
| lower_only | 0.24656 | 98.8545 | 98.1275 | 173 | 98.7159 |
| upper_only | 0.23993 | 98.9297 | 98.0950 | 209 | 98.6346 |
| score_only | 0.24635 | 98.8733 | 97.9850 | 163 | 98.6346 |
| risk48 | 0.23908 | 98.8805 | 98.1700 | 187 | 98.5046 |

At 48 boards, 450 intervals narrowed on average and 142 widened. Mean excess over 95% fell from 3.9038 to 3.8805 pp. For the 516,446 sparse draws the draw-weighted mean width fell from 0.50274 to 0.49297 pp. Pooled excess fell from 4.5870 to 4.5607 pp. Considerable overcoverage remains. The score-only control achieved slightly less overcoverage overall, with a wider interval, more upper misses and a larger maximum sparse gap than risk48.

## Coverage by decision and paid count

Three pilot boards determine the stopping decision (`stops`). The paid count (`paid`) includes the full readings required by the target. This adds a 30-board row and combines decisions at 36 paid boards for the 0.2 pp target. We draw 40,000 times per reachable event and 20,000 times per natural condition. Empty sparse subsets have no rate. The bounds are one-sided Wilson limits with Bonferroni correction by frame and method, computed separately for conditional, sparse and natural outcomes.

| View | Boards | Cells | Min (%) | Bound (%) | Sparse cells | Sparse min (%) | Sparse bound (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stops | 24 | 604 | 96.1875 | 95.8830 | 596 | 96.4705 | 96.0135 |
| stops | 36 | 593 | 97.1675 | 96.9212 | 593 | 97.1203 | 96.4727 |
| stops | 48 | 592 | 98.1700 | 97.8807 | 296 | 98.5046 | 96.6651 |
| paid | 24 | 302 | 96.1875 | 95.8830 | 298 | 97.3910 | 97.0601 |
| paid | 30 | 151 | 96.4350 | 96.1397 | 149 | 96.4705 | 96.0135 |
| paid | 36 | 595 | 96.4200 | 96.1242 | 593 | 96.9117 | 96.3596 |
| paid | 48 | 592 | 98.1700 | 97.8807 | 296 | 98.5046 | 96.6651 |

Across all 1,632 mixed paid conditions the mean width fell 0.64%. Under natural stopping, the mean fell 0.69% across 596 mixed conditions. The lowest natural coverage across all 752 conditions was 96.20% with an adjusted lower bound of 95.85%. These are empirical results conditional on these records. They do not establish a coverage guarantee for a new population.

## Cost, estimation error and alerts

We kept the schedule, selected boards, estimates, scores and alert thresholds fixed. The table shows ordinary draws in the raw phase. Savings refer to the number of readings against the same 315-reading budget. They exclude board purchase prices and staff time.

| Frame | Mean paid boards | Mean records | Saved vs 315 (%) |
| --- | ---: | ---: | ---: |
| legacy51 | 34.97 | 275.90 | 12.41 |
| mix57 | 34.91 | 275.74 | 12.46 |
| mix66 | 28.50 | 256.50 | 18.57 |
| m3 | 28.50 | 256.50 | 18.57 |

The cap was 48. Across the 592 paid 48-board cells, mean RMSE was 0.13089 pp and mean absolute bias 0.00051 pp for both methods. The [detector](../../results/risk48/detector.csv) flagged 266,457 draws, including 174,422 true positives. Recall remained 33.77% and precision 65.46%. It missed 342,024 sparse draws. The 95% checks refer to interval coverage, including those without an alert.

## Reproduce the comparison

Run these commands from the repository root using only the Python standard library. In the balance table start with `target=all`. In [conditions.csv](../../results/risk48/conditions.csv) keep rows with `repeat=14` and `sparse>0`, then sort `gap_change_vs_limit48_pp` in descending numeric order to find the largest increases.

```sh
python3 src/risk48.py --view changes --repeat 14 --source mixed --group paid --stop 48
python3 src/risk48.py --view balance --repeat 14 --source all --cohort all --group sparse
python3 src/risk48.py --view conditions --repeat 14 --source mix57 --scenario new_43 --target 0.4 --format json
python3 src/risk48.py --view mechanism --repeat 13 --source all --cohort all
python3 src/risk48.py --view protection --repeat 14 --source all --cohort all --method risk48
python3 src/risk48.py --view sparse --repeat 14 --source all --group stops --method risk48
python3 src/risk48.py --view detector --repeat 14 --source all --boards 48 --format json
```

This check recomputes the miss counts and gaps directly from the CSV and prints the ten largest increases in the sparse gap.

```sh
python3 - <<'PY'
import csv
with open("results/risk48/conditions.csv", newline="") as f:
    rows = [r for r in csv.DictReader(f) if r["repeat"] == "14"]
assert len(rows) == 592
for side in ("low", "high"):
    def total(field):
        return sum(int(r[field + "_" + side]) for r in rows)
    delta = total("risk48") - total("limit48")
    assert delta == total("new") - total("saved")
    print(side, total("limit48"), total("risk48"), delta)
sparse = [r for r in rows if int(r["sparse"])]
def gap(row, method):
    key = method + "_sparse_"
    return 100 * abs(int(row[key + "low"]) - int(row[key + "high"])) / int(row["sparse"])
for method in ("limit48", "risk48"):
    r = max(sparse, key=lambda r: gap(r, method))
    print(method, r["scenario"], r["target"], r["sparse"], round(gap(r, method), 4))
def change(r):
    return gap(r, "risk48") - gap(r, "limit48")
for r in sorted(sparse, key=change, reverse=True)[:10]:
    print(r["scenario"], r["target"], r["sparse"], round(change(r), 4))
PY
```

The batch run uses the [Python 3.12 environment](../../requirements-within48.txt). Fitting, checking individual schedules and redrawing assignments require the original measurement matrices. We used `--cache` on those three commands. Use a new file for `refit.json`. Both fitted models matched the frozen file byte for byte. On 316 measured schedules the protection and alert flags agreed and the largest endpoint or estimate difference between the CLI and batch was 1.78 × 10⁻¹⁵ pp. The audit and tests use the published tables without any raw records.

```sh
shasum -a 256 -c validation/risk48.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 src/risk48_fit.py --workers 3 --output refit.json
cmp validation/risk48.json refit.json
python3 src/risk48_livecheck.py
python3 src/risk48_batch.py --workers 9
python3 src/risk48_audit.py
python3 -m unittest discover -s tests -p 'test_risk48.py'
```
