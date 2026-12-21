# External validation with frozen estimators and a 48-device cap

[Korean edition](../ko/external51.md) · [Plan](validation/EXTERNAL51_PLAN.md) · [Previous study](block48.md) · [Methods](../../METHODS.md) · [Tables](../../results/external51/)

**External replication of the frozen estimators remains open.** The two new sources contain 12 and 7 devices. Both block48 and quota48 require 345 positions assigned to specific parts. The 48-device limit applies to a single measurement run. A collection of that size alone cannot supply the mapping used by these estimators. None of the public sources checked provided an unused compatible frame. The [eligibility table](../../results/external51/eligibility.csv) records the reasons.

**The separate mixed-frame experiment reduced record demand and RMSE but missed 95% coverage across stopping counts.** The primary models received no performance verdict from this experiment.

## Frozen design and data

We retained the [previous version](https://github.com/Kowntaewook/sram-puf-cli/commit/88be5c747e53712f4166932938a1fc03075f6e07) and [locked inputs, dependencies and endpoints](https://github.com/Kowntaewook/sram-puf-cli/commit/86b5cae8cf07879da2968c6733d943f24a1e7ed2) before scoring. There was no refitting, interval tuning or removal based on outcomes.

- [Nordic nRF52832](https://github.com/AdelaideAuto-IDLab/NoisFre/tree/ee56238332710bbf1c26966a5334c6c8089e9606/data) contributed TEST_0 through TEST_19 at 25C from all 12 public directories, with 65,536 bytes per record. The [collection notes](https://raw.githubusercontent.com/AdelaideAuto-IDLab/NoisFre/ee56238332710bbf1c26966a5334c6c8089e9606/data/Readme.txt) describe the larger number of repeats taken per temperature.
- For the seven [ESP32 boards](https://github.com/kesarawimal/esp32-sram-puf-dataset) we used the first 20 timestamps at the specified 1,024-byte region of the 25C files. Their sensor fields ranged from 15.00 to 66.67°C. Treat the temperature label as a filename only.
- Ten [FMC20 ATxmega128A1 archives](https://doi.org/10.6084/m9.figshare.22693495.v1) came from the collection used in the [M3 study](m3_48.md), which excluded those archives. We used the earliest 20 timestamped readings of 8,192 bytes each. One temporary file had no measurement timestamp. All ten archives shared one header identifier in the selected records. The units here are the archives distinguished by the publisher.
- The 22 unused aged1hr entries from [AuthentiMem](https://sourceforge.net/projects/authentimem/files/) are a different condition in a familiar source. Chip16 and Chip17 in the CY and IDT parts have no RTNV records. Four entries contained 17, 17, 2 and 1 distinct records among 20. We kept all repeats.

We verified the 257 files in the [manifest](../../validation/EXTERNAL51_FILES.csv) and the existing archive. In the [audit](../../results/external51/audit.csv), available counts records inspected in the inputs. For Nordic we downloaded only the 20 scheduled files per unit. No two entries shared an identical selected record. Physical independence of all 51 remains unverified.

## Two separate questions

The reference averages the 36 pair mismatch rates within a nine-record window, then weights each entry equally. Coverage is the fraction of assigned intervals containing this full-frame mean. The 24 overlapping windows comprise the original 20 and two further sets of two combinations. They share records. Paired numbers show independent randomization streams 0 and 1 on these same data. Errors and widths are in percentage points. A pass requires observed coverage of at least 95%.

### 1. What worked within each small frame?

Every entry was measured. On six matched pairs, full6 reads all bits and sample6 draws 128 bits per pair with replacement. They consume identical records. Each window received 20,000 ordinary draws per stream. FMC and aged are supplemental checks.

| Source | Rule | Absolute bias | RMSE | Width | Mean coverage (%) | Passes per 24 |
| --- | --- | --- | --- | --- | --- | --- |
| nordic | full6 | 0.000226 / 0.000347 | 0.069535 / 0.069486 | 0.267700 / 0.267515 | 94.58 / 94.56 | 5 / 3 |
| nordic | sample6 | 0.001390 / 0.001874 | 0.237520 / 0.237346 | 0.944775 / 0.944757 | 94.74 / 94.74 | 7 / 6 |
| esp | full6 | 0.000140 / 0.000151 | 0.030813 / 0.030828 | 0.124276 / 0.124253 | 94.89 / 94.85 | 7 / 3 |
| esp | sample6 | 0.001512 / 0.001669 | 0.305897 / 0.306366 | 1.233052 / 1.232906 | 94.92 / 94.88 | 8 / 6 |
| fmc | full6 | 0.000041 / 0.000057 | 0.009097 / 0.009069 | 0.036270 / 0.036266 | 94.85 / 94.93 | 4 / 8 |
| fmc | sample6 | 0.001411 / 0.001634 | 0.251498 / 0.251041 | 1.003248 / 1.003078 | 94.91 / 94.93 | 8 / 10 |
| aged | full6 | 0.001320 / 0.001089 | 0.154028 / 0.154219 | 0.591873 / 0.591865 | 85.40 / 85.38 | 0 / 0 |
| aged | sample6 | 0.001595 / 0.001198 | 0.209726 / 0.209881 | 0.820171 / 0.820243 | 93.17 / 93.19 | 0 / 1 |

Reading all bits reduced RMSE and width in both new sources. Neither procedure held 95% across all windows. No multiplicity-adjusted lower limit reached 95% in either new source. These small frames cannot test 24, 36 or 48-device stops.

### 2. Do sampling and width choices transfer to a different composition?

We kept the three pilots, decision rule, reservations and radius tables for 51 mixed entries. We changed the residual allocation. The pooled design samples uniformly from the remainder, while grouped samples within each of four sources. Both use the quota48 radius. The narrow variant uses the same grouped estimate and only changes to the block48 radius. These are exploratory designs.

**Paid count** averages 264 cells equally. Lower-bound passes use the one-sided Bonferroni-adjusted Wilson limit for each phase, stream, method and view. This lower limit reflects Monte Carlo uncertainty.

| Design | Absolute bias | RMSE | Width | Mean coverage (%) | Passes | Lower-bound passes |
| --- | --- | --- | --- | --- | --- | --- |
| pooled | 0.001997 / 0.002099 | 0.188590 / 0.188305 | 0.649091 / 0.649091 | 90.31 / 90.37 | 83 / 81 | 60 / 61 |
| grouped | 0.001547 / 0.001953 | 0.166531 / 0.166493 | 0.649091 / 0.649091 | 92.78 / 92.76 | 134 / 131 | 116 / 115 |
| narrow | 0.001547 / 0.001953 | 0.166531 / 0.166493 | 0.443636 / 0.443636 | 81.66 / 81.67 | 55 / 55 | 52 / 52 |

**Decision count** covers 288 cells. The grouped design passed 147 and 144, and narrow passed 55 in each stream. At 0.2 pp both early decisions cost 36 entries. We sampled that event separately at its natural mixture of stopping probabilities. At 0.3 pp a stop at 24 costs 30.

| View | Count | Cells | grouped min (%) | Passes | narrow min (%) | Passes |
| --- | --- | --- | --- | --- | --- | --- |
| stops | 24 | 96 | 76.73 / 76.75 | 33 / 34 | 63.95 / 63.50 | 0 / 0 |
| stops | 36 | 96 | 80.50 / 80.27 | 52 / 52 | 59.98 / 59.52 | 3 / 3 |
| stops | 48 | 96 | 91.82 / 92.27 | 62 / 58 | 72.26 / 72.97 | 52 / 52 |
| paid | 24 | 48 | 76.73 / 76.75 | 9 / 9 | 64.12 / 63.50 | 0 / 0 |
| paid | 30 | 24 | 78.77 / 78.42 | 11 / 12 | 63.95 / 63.55 | 0 / 0 |
| paid | 36 | 96 | 80.50 / 80.27 | 52 / 52 | 59.98 / 59.52 | 3 / 3 |
| paid | 48 | 96 | 91.82 / 92.27 | 62 / 58 | 72.26 / 72.97 | 52 / 52 |

The lowest narrow coverage in both streams occurred at first_with_late, target 0.3 pp and count 36. Narrowing average paid-count width by 31.65% left 209 cells below 95% in each stream. These results do not support adopting the narrower intervals.

## Cost and accuracy

In the original 20 windows all three exploratory designs averaged 34.98 entries and 275.93 records in stream 0, then 34.97 entries and 275.91 records in stream 1. Peak use was 48. Always using 48 with the same reservations requires 315 records on average. [Record demand](../../results/external51/savings.csv) fell about 12.4%. The roughly 6.38% reduction relative to the earlier 41.24 devices and 294.72 records is descriptive because the populations differ. Costs exclude additional conditional simulations. There were no monetary or physical boot time measurements.

A [post hoc identity check](../../results/external51/diagnostic.csv) computed mean squared error over all 20,825 pilot triples per window. Mean paid-count RMSE fell 11.61% from 0.188302 pp for pooled to 0.166433 pp for grouped. It was smaller in all 264 cells. The between-entry component fell from 0.036755 to 0.028587 pp². The record selection components were similar at 0.005687 and 0.005659 pp². Both estimates have conditional expectation equal to the frame mean for any pilot set. Their small simulated absolute bias differences reflect finite repetitions and cannot demonstrate structural bias reduction.

## Earlier portable rules

The mixed frame also meets the size requirements of five, six and fixed46. These use the older sequential 24, 36 and 48-device decisions. Means of errors and widths cover only evaluable cells among the 288 decision cells in each stream.

| Rule | Evaluable | Unresolved | Absolute bias | RMSE | Width | Min coverage (%) | Passes |
| --- | --- | --- | --- | --- | --- | --- | --- |
| five | 210 / 210 | 78 / 78 | 0.06156 / 0.06125 | 0.32999 / 0.32978 | 1.31746 / 1.31803 | 72.30 / 72.23 | 93 / 93 |
| six | 210 / 210 | 78 / 78 | 0.06126 / 0.06133 | 0.31876 / 0.31897 | 1.28410 / 1.28385 | 72.25 / 72.02 | 86 / 88 |
| fixed46 | 210 / 210 | 78 / 78 | 0.00719 / 0.00706 | 0.10985 / 0.11001 | 0.44562 / 0.44571 | 88.60 / 88.65 | 51 / 50 |

When fewer than 3,000 ordinary draws supported a cell, we sought 6,000 conditional draws in up to 300,000 proposals. In each stream 78 cells still had fewer than 3,000 and remain unresolved. A lack of observations does not prove impossibility. Mean record counts for five, six and fixed46 were 190.45, 206.45 and 348.65 in the first run across the original 20 windows. Even fixed46 can cost 48 devices after including the stopping requests. The two lower-cost procedures had higher RMSE and wider intervals than fixed46.

## Reproduction

Inspect the [overall](../../results/external51/overall.csv), [phase](../../results/external51/summary.csv), [cell](../../results/external51/cells.csv) and [paired difference](../../results/external51/changes.csv) tables using only the standard library. Differences subtract the control from the candidate.

```sh
python3 src/external51.py --view eligibility --method block48
python3 src/external51.py --view overall --source nordic
python3 src/external51.py --view overall --source mix --group paid --stop all
python3 src/external51.py --view overall --group stops --method narrow
python3 src/external51.py --view savings --source mix --phase raw
python3 src/external51.py --view cells --group stops --method six --status unresolved --format csv
python3 src/external51.py --view diagnostic --group paid --method grouped --format csv
python3 -m unittest discover -s tests -p test_external51.py
```

Regeneration used Python 3.12, NumPy 1.26.4, h5py 3.11.0 and requests. Place the existing AuthentiMem data.mat at `raw/authentimem/data.mat`. The repository excludes raw inputs.

```sh
shasum -a 256 -c validation/external51.sha256
python3 src/external51_source.py --fetch --audit
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/external51_batch.py --workers 4
```

A direct replication needs a separate population compatible with the original allocation. A future estimator supporting arbitrary frame sizes should be frozen with its evaluation criteria before accessing another fresh source.
