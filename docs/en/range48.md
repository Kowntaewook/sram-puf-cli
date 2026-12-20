# Bounded corrections and interval width

[Korean edition](../ko/range48.md) · [Plan](validation/RANGE48_PLAN.md) · [First candidate](validation/RANGE48_POLICY.md) · [Follow-up](validation/RANGE48_BALANCE.md) · [Methods](../../METHODS.md) · [CLI](../../src/range48.py) · [Follow-up tables](../../results/range48/balance/)

**At the same measurement cost, mean absolute bias fell 0.18%, RMSE fell 0.29% and interval width fell 4.13% across 200 natural stopping conditions.** These estimates compare the follow-up `balanced` with the previous `robust` on identical assignments. Observed coverage reached 95% in all 3,552 stop-specific cells. With two compositions omitted from training, absolute bias remained 0.73% above `guard`.

## Two groups of 56 share only 12 conditions

The target is the mean bit mismatch rate across the specified boards and all 36 pairs of nine startup records. Natural stopping means applying the actual decision rule at 24, 36 or 48 boards. The label `natural` refers to an earlier estimator evaluated under that rule.

- **The 56 historical losses** come from the 200 primary conditions in the [previous study](robust48.md) where both errors rose from `natural` to `robust`. The [error decomposition](../../results/range48/history.csv) shows the same direction in both streams for all 56. Simultaneous comparisons supported 52. The counts were 21, 19, 14 and 2 for targets of 0.2, 0.3, 0.4 and 0.5 pp.
- **The 56 matched omissions** cover seven compositions where training could exclude both the evaluated composition and `middle20`, two windows and four targets. Holding this set fixed separates the effect of refitting from the effect of changing the evaluation set.

In the first group, **observations reaching 48 boards accounted for most of the increase**. Both errors also rose at 48 boards in 55 conditions. At natural stops, the shape correction alone produced 54 losses and damping alone produced 23. The total increase in cell MSE was 0.076112 pp². Weighting by actual stop frequencies attributed 0.074688 pp² (98.13%) to 48 boards. A separate decomposition assigned 0.045205 pp² (59.39%) to variance and 0.030907 pp² to squared bias. The variance of the correction contributed 0.031925 and twice its covariance with the old error contributed 0.013280. The correction often reinforced the existing error.

In the second group the [absolute bias gap to guard](../../results/range48/gap.csv) was +0.000697 pp with full training, +0.000666 with one omission and +0.000668 (+1.09%) with two. The gap was already present before refitting. Underestimation deepened for `thin_low` and overestimation grew for `thin_high` and `upper20`. Together these contributed +0.07645 pp to the sum of absolute bias changes. The remaining 32 cells contributed −0.03907 pp. By target, the 0.5 pp cells alone contributed +0.05964 pp, exceeding the net +0.03738 pp.

## Why there are two candidates

The [first candidate](../../src/range48_external.py) `range` uses observed score frequencies and the reserved scores and caps the adjustment at ±0.04 pp. It keeps the previous interval midpoint and trims each end by 0.015–0.035 pp for seven common pairs of targets and stops. Five rare pairs retain the previous point and interval. Prediction requires no manufacturer, composition name, population truth or unobserved score.

We froze the rule at 4710d72 and ran the [first evaluation](../../results/range48/aggregate.csv) on 23005011 and 23005021. Mean absolute bias at natural stops fell from 0.050589 to 0.050357 pp (0.46%) and RMSE from 0.188828 to 0.188440 pp (0.21%). The historical 56 improved by 1.03% and 0.36%, with 20 joint gains and six joint losses. Across the 32 cells of the four previously unscored removals, the reductions were 0.36% and 0.24%. However, equal weighting of the 600 stop cells raised RMSE by 0.19%. The increase was 8.32% at 0.5 pp and 48 boards.

We then froze `balanced` at 759b170. It keeps half of the additional adjustment, reducing this fraction to one third at 0.5 pp and 48 boards. We rescored both candidates and the controls together on new ordinary assignments 23405011 and 23405021. All tables below refer to this follow-up alone.

## Errors on common assignments

All errors are in percentage points. Natural stopping pools the errors of the reached stops within each composition, window and target before computing bias and RMSE. We then average absolute bias and RMSE separately over cells. Equal-stop summaries give each stop within each cell the same weight. See the [overall comparisons](../../results/range48/balance/aggregate.csv) and [matched comparisons](../../results/range48/balance/matched.csv).

| Method | Natural bias magnitude | Natural RMSE | Equal-stop bias magnitude | Equal-stop RMSE | Double omission bias magnitude | Double omission RMSE |
| --- | --- | --- | --- | --- | --- | --- |
| guard | 0.0519123 | 0.1903659 | 0.0527821 | 0.2107155 | 0.0615267 | 0.2040913 |
| natural | 0.0509209 | 0.1887696 | 0.0523075 | 0.2093186 | 0.0638176 | 0.2033107 |
| robust | 0.0506712 | 0.1886266 | 0.0517005 | 0.2084190 | 0.0621356 | 0.2029887 |
| range | 0.0504322 | 0.1882380 | 0.0515299 | 0.2088212 | 0.0618432 | 0.2028269 |
| balanced | 0.0505778 | 0.1880827 | 0.0516358 | 0.2082990 | 0.0619744 | 0.2026144 |

The next table shows `robust` → `balanced`. The first row covers 25 compositions, two windows and four targets. Some subsets overlap, including the older 48 and the four additional removals.

| Group | Cells | Absolute bias (pp) | RMSE (pp) | Width (pp) | Both down / up |
| --- | --- | --- | --- | --- | --- |
| Natural stops | 200 | 0.0506712 → 0.0505778 | 0.1886266 → 0.1880827 | 1.1209955 → 1.0747245 | 68 / 29 |
| Historical losses | 56 | 0.0601551 → 0.0598222 | 0.1820662 → 0.1816136 | 1.0882503 → 1.0470281 | 23 / 4 |
| Complement | 144 | 0.0469830 → 0.0469828 | 0.1911779 → 0.1905985 | 1.1337298 → 1.0854954 | 45 / 25 |
| Older 48 | 48 | 0.0561394 → 0.0559849 | 0.1694134 → 0.1690995 | 1.1068475 → 1.0629309 | 20 / 15 |
| 24 boards | 200 | 0.0506019 → 0.0511418 | 0.2319632 → 0.2298056 | 1.2450000 → 1.2325000 | 3 / 0 |
| 36 boards | 200 | 0.0541307 → 0.0539324 | 0.2125833 → 0.2132938 | 1.1975000 → 1.1750000 | 21 / 22 |
| 48 boards | 200 | 0.0503689 → 0.0498331 | 0.1807104 → 0.1817976 | 1.1000000 → 1.0510000 | 53 / 45 |
| Equal stops | 600 | 0.0517005 → 0.0516358 | 0.2084190 → 0.2082990 | 1.1808333 → 1.1528333 | 77 / 67 |
| Four removals | 32 | 0.0498841 → 0.0498546 | 0.1829924 → 0.1824069 | 1.1200592 → 1.0736305 | 11 / 4 |
| All 37 compositions | 296 | 0.0487688 → 0.0486918 | 0.1860637 → 0.1854909 | 1.1206079 → 1.0742736 | 102 / 40 |

- In the two streams, absolute bias at natural stops fell 0.182% and 0.162%, and RMSE fell 0.290% and 0.287%. [Monte Carlo standard errors](../../results/range48/balance/uncertainty.csv) for the pooled mean changes were 0.00000724 and 0.00000300 pp. Simultaneous comparisons supported 61 of 68 joint gains and 25 of 29 joint losses. The 0.4 pp target accounted for 18 of those 29 losses.
- For the 56 historical losses, mean absolute bias fell 0.55% and RMSE fell 0.25%. There were 23 joint gains, four joint losses and 29 mixed cases. Absolute bias barely changed in the other 144. Against the earlier `natural` estimator, the [number of joint losses](../../results/range48/balance/transitions.csv) rose from 56 to 60. There were 49 retained, seven resolved and 11 new losses.
- Equal weighting across stops reduced absolute bias by 0.125% and RMSE by 0.058%. Absolute bias rose 1.07% at 24 boards. RMSE rose 0.33% and 0.60% at 36 and 48 boards. The increase in RMSE for the 0.5 pp target at 48 boards was 8.35% for `range` and 2.67% for `balanced` on the follow-up draws.
- Under double omission, both errors fell against `robust` by 0.26% and 0.18%, respectively. On these same assignments, the gap in absolute bias to `guard` narrowed from +0.99% to +0.73%, and RMSE was 0.72% below `guard`. Mean [RMS movement from each full fit](../../results/range48/balance/stability.csv) fell 11.80%, from 0.0005131 to 0.0004525 pp. It was smaller still for `range` at 0.0004188 pp.

## Coverage and measurement cost

The [888 external cells](../../results/range48/balance/external_stops.csv) cover 37 compositions, two windows, four targets and three stops. We retained the previous [2,664 XMC cells](../../results/range48/balance/stops.csv). These are pooled minimum observed coverages and minima of one-sided Wilson lower bounds with a Bonferroni adjustment across 3,552 cells.

| Stop | XMC min (%) | XMC lower (%) | External min (%) | External lower (%) | External mean (%) |
| --- | --- | --- | --- | --- | --- |
| 24 | 95.9959 | 95.8600 | 97.0000 | 95.9319 | 99.4662 |
| 36 | 95.7782 | 95.5732 | 96.9848 | 96.3751 | 99.3305 |
| 48 | 95.8029 | 95.4037 | 96.7647 | 96.3347 | 98.3550 |

Across the 888 external cells, mean coverage fell from 99.21% to 99.05% and width from 1.18083 to 1.15283 pp. Average coverage remains above 95%. At the 200 primary natural stops, coverage fell from 98.69% to 98.40% and width from 1.12100 to 1.07472 pp. The coverage change comes entirely from trimming. Moving the interval with the point in the [first replay](../../results/range48/external_stops.csv) yielded a 96.09% minimum and 95.23% adjusted lower bound. In the follow-up the two streams had external adjusted minima of 95.04% and 95.44%. The 192 single and [168 double omission cells](../../results/range48/balance/double_stops.csv) had observed minima of 96.79% and 96.81%.

Primary assignments averaged 45.081 boards and 306.243 records for each method. A stop decision at 24 still needs the 36 reserved boards at a target of 0.2 pp. The union of reserved and reached boards never exceeded 48. The [archived cost comparison](../../results/pool48/cost.csv) retains the 30.49% reduction in measurement cycles on XMC2015 and the 28.63% reduction in modeled cost on XMC2016 against fixed46.

## Scope and reproduction

Each stream used 50,000 ordinary assignments per composition and window shared across the four targets. An additional 3,000 conditional draws per rare pair contributed only to the stop-specific results. We reused these draws in the follow-up since both candidates have identical rare predictions. All four initially held removals had been examined before the follow-up.

[Calibration](../../src/range48_pilot.py) used 17 earlier compositions and 50 simulated removals. Historical loss labels from 37 of the 56 cells entered training directly. The eight omission configurations were excluded from fitting the new layer but share underlying boards. Prior results informed feature and objective choices. Coefficients were refitted within each omission while those choices stayed fixed. Transfer to new manufacturing lots remains untested.

NumPy issued matrix multiplication warnings. We checked finite values in the paired and summary tables for both experiments. For the first window of original, second of thin_low and first of middle_mix, replacing matrix products with explicit contractions reproduced all inclusion counts across 3,600 rows. The largest discrepancy in bias, RMSE or width was below 8×10⁻¹⁶ pp.

Read stored results from the repository root with the Python standard library.

```sh
python3 src/range48.py
python3 src/range48.py --view history --group loss56
python3 src/range48.py --view gap --scheme double
python3 src/range48.py --balanced
python3 src/range48.py --balanced --group loss56
python3 src/range48.py --balanced --group stops
python3 src/range48.py --balanced --cohort held
python3 src/range48.py --balanced --view matched --phase replay --scheme double --group ordinary
python3 src/range48.py --balanced --view stability --scheme double --group ordinary
python3 src/range48.py --balanced --view external_stops --method balanced
python3 src/range48.py --balanced --view double_stops --method balanced_double
python3 src/range48.py --view stops
python3 src/range48.py --balanced --scope external --input examples/center48.json --total 345 --target-rmse 0.5 --stop 24
```

To regenerate the tables with the original AuthentiMem file, install NumPy, SciPy, h5py and a C++17 compiler. Both replay scripts accept `--portable` to run without the compiler. Use a separate checkout since these commands overwrite the tables.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
data=raw/authentimem/data.mat
python3 -B src/range48_pilot.py --data "$data" --workers 5
python3 -B src/range48_mixture.py --data "$data" --workers 5
python3 -B src/range48_report.py
python3 -B src/range48_follow.py --data "$data" --workers 5
python3 -B src/range48_report.py --balanced
python3 -B -m unittest discover -s tests -p test_range48.py
```
