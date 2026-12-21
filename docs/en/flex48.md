# Confidence intervals from the current sample on changing device populations

[Korean edition](../ko/flex48.md) · [Protocol](validation/FLEX48_PLAN.md) · [Equations](../../METHODS.md) · [Previous study](external51.md) · [Tables](../../results/flex48/)

**Both streams cleared 95% in all 288 stopping cells and 264 paid-count cells on legacy51 and the partially new mix57.** Wider intervals recovered coverage on the same assignments. Mean coverage exceeded 99%, leaving room to reduce width. A fully independent cohort of at least 48 fresh devices remains untested.

## Why coverage reached 59.52%

The [index cell](../../results/flex48/diagnosis.csv) was first_with_late at 0.3 pp and 36 devices in stream 1. Thirty units received nine readings and six received three, for 288 records total. The frame mean was 4.277859%. In the [previous exact calculation](../../results/external51/diagnostic.csv), averaging conditional variances over 3,705 eligible pilot sets gives 0.042990 pp² (77.8%) from unit sampling and 0.012267 pp² (22.2%) from short readings. The design RMSE was 0.23507 pp. The narrow radius of 0.20 pp was only 0.85 times this error.

Reducing the grouped radius from 0.31 to 0.20 pp missed 1,310 more times on the same 6,000 assignments. Every method in the following table has the same point estimate and empirical RMSE of 0.23417 pp in this cell. The last two columns count stopping cells with at least 95% observed coverage out of 288. Paired values refer to streams 0 and 1.

| Method | Hits in index cell | Coverage (%) | Width (pp) | legacy51 passes | mix57 passes |
| --- | --- | --- | --- | --- | --- |
| narrow | 3571 | 59.52 | 0.400 | 55 / 55 | 36 / 35 |
| grouped | 4881 | 81.35 | 0.620 | 147 / 144 | 131 / 131 |
| normal | 5505 | 91.75 | 0.891 | 1 / 1 | 0 / 0 |
| no_pool | 5796 | 96.60 | 1.308 | 224 / 224 | 203 / 205 |
| equal_scale | 5889 | 98.15 | 1.276 | 287 / 287 | 288 / 288 |
| flex48 | 5917 | 98.62 | 1.386 | 288 / 288 | 288 / 288 |

The normal rule multiplies the stratified standard error by 1.96. To guard against underestimating variability, flex48 also considers the variance after pooling sampled residual scores and increases the multiplier with the proportion of short readings. The no_pool control removes the pooled floor and equal_scale holds the multiplier at 2.65. Both safeguards were needed to pass every legacy stopping cell. The index cell alone would have missed this distinction.

## Validation scope

We [froze the procedure](https://github.com/Kowntaewook/sram-puf-cli/commit/382e69714111a956c76e698aa287ac3a74469d80), [files](../../validation/FLEX48_FILES.csv) and comparisons before scoring the new sources. Nine legacy windows informed the multiplier, including a window labeled held. That label preserves the previous classification only.

- legacy51 replays earlier assignments. In mix57 we retained 12 Nordic, 7 ESP32 and 22 aged entries, then included 10 SCuM and 6 L-PoPI entries. This reuses 41 entries.
- mix66 combines 50 TalTech P6 units with the 16 new entries at ranks 2–10. The m3 frame uses two earlier windows on 154 IoT-LAB devices. The 36-device decision in mix66 was possible only at 0.2 pp. Neither frame could reach 48.
- In each stream we generated 20,000 ordinary assignments per window and target. We enumerated every possible pilot triple. Early decisions received 6,000 conditional assignments each. When fewer than 3,000 ordinary draws reached 48 we drew 6,000 separately if reachable. Repeated streams and overlapping windows reuse devices.

## Stopping and paid counts

All reachable cells passed in both streams. Lower limits measure Monte Carlo uncertainty using one-sided Wilson limits with Bonferroni correction per frame, stream, phase, method and view. Dashes mark impossible events.

| Frame | Decision | Reachable / planned | Min coverage (%) | Min adjusted lower limit (%) |
| --- | --- | --- | --- | --- |
| legacy51 | 24 | 96/96 | 98.08 / 98.20 | 97.35 / 97.49 |
| legacy51 | 36 | 96/96 | 98.15 / 98.08 | 97.43 / 97.35 |
| legacy51 | 48 | 96/96 | 97.41 / 97.41 | 96.51 / 96.63 |
| mix57 | 24 | 96/96 | 98.72 / 98.73 | 98.23 / 98.25 |
| mix57 | 36 | 96/96 | 98.68 / 98.75 | 98.19 / 98.27 |
| mix57 | 48 | 96/96 | 98.83 / 98.86 | 98.30 / 98.32 |
| mix66 | 24 | 4/4 | 99.95 / 100.00 | 99.80 / 99.88 |
| mix66 | 36 | 1/4 | 100.00 / 100.00 | 99.88 / 99.88 |
| mix66 | 48 | 0/4 | — | — |
| m3 | 24 | 8/8 | 97.70 / 97.90 | 97.08 / 97.30 |
| m3 | 36 | 0/8 | — | — |
| m3 | 48 | 0/8 | — | — |

Reservations may increase the actual count. At target 0.2 pp, stopping at 24 or 36 always costs 36 units. The following averages use **paid-count cells**. Errors and widths are in pp. The pooled design samples a single group. The grouped and flex48 procedures share the same stratified sample.

| Frame | Reachable / planned | pooled RMSE | flex48 RMSE | grouped width | flex48 width | Mean coverage (%) |
| --- | --- | --- | --- | --- | --- | --- |
| legacy51 | 264/264 | 0.18859 / 0.18831 | 0.16653 / 0.16649 | 0.649 / 0.649 | 1.072 / 1.072 | 99.38 / 99.38 |
| mix57 | 264/264 | 0.20950 / 0.20937 | 0.17862 / 0.17870 | 0.649 / 0.649 | 1.199 / 1.199 | 99.75 / 99.74 |
| mix66 | 4/11 | 0.07283 / 0.07279 | 0.04392 / 0.04379 | 0.755 / 0.755 | 0.382 / 0.381 | 99.98 / 100.00 |
| m3 | 8/22 | 0.02201 / 0.02195 | 0.02201 / 0.02195 | 0.755 / 0.755 | 0.115 / 0.115 | 98.10 / 98.14 |

Over the original 20 windows, legacy51 averaged 34.98 units and 275.93 records in stream 0 and 34.97 units and 275.91 records in stream 1. Mix57 averaged 34.91 units and 275.74 records, then 34.90 units and 275.71 records. Peak use was 48. These counts save about 12.4% and 12.5% respectively against the matched always-48 mean of 315 records. [Cost](../../results/flex48/savings.csv) counts distinct records in ordinary draws. We did not measure monetary costs or physical boot times.

The [previous 11.61% design RMSE gain](external51.md) remains intact because the sample and point estimator were unchanged. Observed RMSE on mix57 was about 14.7% below pooled in both streams. Changing intervals alone leaves point estimates and absolute bias unchanged. Mean paid-count width on legacy51 rose from 0.444 pp with narrow to 1.072 pp. On the low-dispersion M3 frame it fell from 0.565 to 0.115 pp.

## Separate tests on two new sources

The [SCuM directory](https://github.com/bkorecic/scum-sram-evaluation/tree/931f15c6911b4696df54276550e62cc733a555d9/results) contains ten labels. A [later distribution](https://github.com/Sara-Fa/SRAM-PUF-key-generation#readme) describes nine chips, so we report labels. The [six ESP32 boards](https://github.com/bouchrarguig-byte/L-PoPI-Revised-Implementation/tree/4d4e5a0c4231f4c09e24431541b6320b8034417e/experiments/esp32_multidevice_D0_D5) in the [L-PoPI study](https://www.mdpi.com/2624-831X/7/4/91) come from a separate source from the earlier ESP32 data. The [audit](../../results/flex48/audit.csv) found 20 distinct records per entry across 16 entries. We verified file sizes and publisher identifiers and read only fixed byte frames from SCuM.

We used the same six pairs per device and included every device. Only the multiplier changes. Pass counts are out of 24 windows. RMSE and width are in pp. Neither source alone reaches 24, so this comparison cannot assess early stopping.

| Source | Method | Passes | Min coverage (%) | RMSE | Width |
| --- | --- | --- | --- | --- | --- |
| scum | full6 | 4 / 1 | 94.42 / 94.43 | 0.004316 / 0.004317 | 0.01726 / 0.01726 |
| scum | flex48 | 24 / 24 | 99.43 / 99.44 | 0.004316 / 0.004317 | 0.02578 / 0.02578 |
| lpopi | full6 | 6 / 7 | 94.53 / 94.61 | 0.068216 / 0.068206 | 0.27647 / 0.27652 |
| lpopi | flex48 | 24 / 24 | 99.29 / 99.33 | 0.068216 / 0.068206 | 0.40611 / 0.40620 |

## Use and reproduction

Existing estimators remain available. The new reporting and measurement CLI needs only the standard library. The pilot values 2, 3 and 5 illustrate input syntax.

```sh
python3 src/flex48.py --view diagnosis --repeat 1
python3 src/flex48.py --view overall --method flex48 --group stops
python3 src/flex48.py --view overall --method flex48 --group paid --stop all
python3 src/flex48.py --view savings --method flex48 --phase raw
python3 src/flex48.py --view overall --source scum
python3 src/flex48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19
python3 src/flex48.py --schedule --sizes 12 7 10 22 6 --target 0.3 --seed 19 --pilot 2 3 5
```

Number units from one in group order. Pass each of the three pilot means over 36 pairs through --pilot. Append a percentage list named `pairs_pct` to every row in the second schedule. Use lexicographic pairs of the assigned positions, 36 for nine readings and three for a triple. Small frames explicitly list six pairs and need one stage. Remove --schedule and --pilot and use `--input measured.json` with the same other arguments. A zero variance estimate produces an unresolved interval and counts as a miss.

Regeneration used Python 3.12, NumPy 1.26.4, h5py and requests. Prepare the earlier [external51 files](external51.md) and [M3 archives](m3_48.md) in raw/m3 for M3. With both previous local pair caches add `--legacy-cache` to the batch command. Both paths verify the input matrix hashes.

```sh
shasum -a 256 -c validation/flex48.sha256
python3 src/flex48_source.py --fetch
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 src/flex48_batch.py --workers 4
python3 -m unittest discover -s tests -p test_flex48.py
```

Review identified a floating-point variance artifact for constant rows. We retained the [initial digests](../../validation/flex48_initial.sha256) and made variance exactly zero for identical values. Multipliers and allocation were unchanged. All eight output tables were byte-identical before and after this numerical fix. Observed coverage does not establish a guarantee on future populations.
