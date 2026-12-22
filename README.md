# SRAM PUF reliability under a measurement budget

[한국어](README.ko.md) · [Methods](METHODS.md) · [Experiment reports](docs/en/README.md) · [Validation plans](docs/en/validation/README.md) · [Transfer study](docs/en/transfer48.md) · [Consecutive starts and unlabeled UNO records](docs/en/balance48.md) · [Consecutive-start bias](docs/en/center48.md) · [Adjustment by stop](docs/en/tail48.md) · [Bias and RMSE](docs/en/moment48.md) · [Holdout checks](docs/en/stable48.md) · [Narrower intervals](docs/en/narrow48.md) · [Unseen windows](docs/en/bridge48.md) · [Year bias and width](docs/en/scale48.md) · [Adaptive intervals](docs/en/local48.md) · [Error prediction](docs/en/trim48.md) · [Bias weighting](docs/en/guard48.md) · [Cross-year transfer](docs/en/fold48.md) · [Paired errors](docs/en/paired48.md) · [Missing training windows](docs/en/resilient48.md) · [Automatic center selection](docs/en/switch48.md) · [Selection accuracy](docs/en/rank48.md) · [Independent SRAM validation](docs/en/residual48.md) · [Coverage by stop](docs/en/strata48.md) · [Variance and manufacturer-free estimates](docs/en/variance48.md) · [Chip composition](docs/en/shift48.md) · [Bias at rare stops](docs/en/response48.md) · [Correction strength](docs/en/joint48.md) · [Narrower intervals and external estimation errors](docs/en/taper48.md) · [Bias, variance and asymmetric intervals after stopping](docs/en/margin48.md) · [Automatic choice of the final correction](docs/en/select48.md) · [Composition holdouts and signed corrections](docs/en/shrink48.md) · [How much depends on middle20?](docs/en/pool48.md) · [Natural stopping and bias at 48 chips](docs/en/natural48.md) · [Refitting the correction after removing chip groups](docs/en/robust48.md) · [Bounded corrections and interval width](docs/en/range48.md) · [Independent M3 replay](docs/en/m3_48.md) · [Results](results/m3_48/)

How many boards and power cycles do we need to estimate how often SRAM bits change between starts? This command-line research project replays public measurements, compares sampling plans, and checks whether confidence intervals still cover the reference value after early stopping.

The target is the **mean bit mismatch rate across all boards and all 36 pairs of nine specified records**. The reference changes when the board list or the nine records change. The analysis measures repeatability. It cannot establish authentication success, key security, or performance on a future manufacturing lot.

## Run a comparison

Use Python 3.11 or newer from the repository root. The reporting commands and live calculators use the standard library and work offline with the included tables. No measurement equipment is required.

```sh
python3 puf.py compare
python3 src/equal48.py --view changes --repeat 16 --source mixed --group paid --stop 48
python3 src/lower48.py --view changes --repeat 15 --source mixed --group paid --stop 48
python3 src/risk48.py --view changes --repeat 14 --source mixed --group paid --stop 48
python3 src/limit48.py --view changes --repeat 13 --source mixed --group paid --stop 48
python3 src/within48.py --view changes --repeat 12 --source mixed --group paid --stop 48
python3 src/sides48.py --view changes --repeat 11 --source mixed --group paid --stop 48
python3 src/tailfit48.py --view changes --repeat 10 --source mixed --group paid --stop 48
python3 src/recover48.py --view changes --repeat 9 --source mixed --group paid
python3 src/recall48.py --view summary --repeat 8 --source mixed --group paid --stop 48
python3 src/duet48.py --view summary --repeat 7 --source mixed --group paid --stop 48
python3 src/gate48.py --view summary --repeat 6 --source mixed --group paid --stop all
python3 src/upper48.py --repeat 5 --method upper48 --group paid --stop all
python3 src/blend48.py --panel check --method blend48 --group paid --stop all
python3 src/radius48.py --panel fresh --method radius48 --group stops --stop all
python3 src/flex48.py --view overall --method flex48 --group stops
python3 src/flex48.py --view diagnosis --repeat 1
python3 src/external51.py --view overall --source mix --group paid --stop all
python3 src/block48.py --phase raw --group stops --repeat 0
python3 src/block48.py --view paid --method block48 --stop 36 --format csv
python3 src/quota48.py --phase raw --group stops
python3 src/quota48.py --view paid --method quota48 --stop 36 --format csv
python3 src/lean48.py --phase raw --group stops
python3 src/lean48.py --phase raw --group loss46
python3 src/lean48.py --view history
python3 src/native48.py --phase raw
python3 src/native48.py --view stress
python3 src/band48.py --view precision --stop 36
python3 src/band48.py --view zoom
python3 src/band48.py --phase completed
python3 src/order48.py --view precision --stop 36
python3 src/order48.py --phase completed
python3 src/align48.py --group natural
python3 src/align48.py --view precision --phase pooled
python3 src/selective48.py --phase fresh
python3 src/selective48.py --phase fresh --group stops
python3 src/drift48.py --phase repeat
python3 src/drift48.py --view history
python3 src/drift48.py --view follow --kind conditional
python3 src/m3_48.py --group natural
python3 src/m3_48.py --view stops --method balanced
python3 src/m3_48.py --view savings --target all
python3 src/range48.py --balanced
python3 src/range48.py --balanced --group loss56
python3 src/range48.py --balanced --view matched --phase replay --scheme double --group ordinary
python3 src/range48.py --balanced --view external_stops --method balanced
python3 src/range48.py
python3 src/robust48.py
python3 src/robust48.py --group loss48
python3 src/robust48.py --group 24
python3 src/robust48.py --view matched --cohort matched --phase replay --group ordinary
python3 src/robust48.py --view recheck --method robust
python3 src/natural48.py
python3 src/natural48.py --group 48
python3 src/natural48.py --group loss146
python3 src/natural48.py --view transitions --transition new
python3 src/natural48.py --view external_stops --method natural
python3 src/pool48.py --view aggregate --cohort combined
python3 src/pool48.py --view aggregate --group loss158
python3 src/pool48.py --view aggregate --group other33
python3 src/pool48.py --view fold_summary --scheme double --change all
python3 src/pool48.py --view external_stops --method guard
python3 src/shrink48.py --view aggregate --group focus9
python3 src/shrink48.py --view fold_summary --change all
python3 src/shrink48.py --view sensitivity --change all
python3 src/shrink48.py --view external_stops --method shrink
python3 src/shrink48.py --view stops --method shrink
python3 src/select48.py --view aggregate --group loss35
python3 src/select48.py --view aggregate --cohort previous
python3 src/select48.py --view breakdown --group loss35 --reference taper --stop 36
python3 src/select48.py --view external_stops --method select
python3 src/select48.py --view stops --method select
python3 src/margin48.py --view aggregate --group loss47
python3 src/margin48.py --view aggregate --group loss8
python3 src/margin48.py --view external_stops --method margin
python3 src/margin48.py --view stops --method margin
python3 src/taper48.py --view aggregate --group loss13
python3 src/taper48.py --view aggregate --group loss7
python3 src/taper48.py --view aggregate --group loss11
python3 src/taper48.py --view external_stops --method taper
python3 src/taper48.py --view stops --method taper
python3 src/joint48.py --scaled --group loss3
python3 src/joint48.py --scaled --view stops --method joint
python3 src/joint48.py --view aggregate --group loss25
python3 src/joint48.py --view aggregate --group loss15
python3 src/response48.py --group loss2
python3 src/response48.py --view stable_aggregate --group loss19
python3 src/response48.py --view stable_summary --change upper20 --group stops
python3 src/response48.py --view stops --method response
python3 src/shift48.py --group loss8
python3 src/shift48.py --view stops --method shift
python3 src/shift48.py --view aggregate --method tilt_free
python3 src/shift48.py --view ablation_summary --change thin_low --group stops
python3 src/variance48.py --group loss11
python3 src/variance48.py --view stops
python3 src/variance48.py --view mixture_summary --change original --group stops
python3 src/strata48.py --group total
python3 src/strata48.py --view gaps
python3 src/strata48.py --view external_summary --group stops --width adaptive
python3 src/residual48.py --refined --group total
python3 src/residual48.py --view external --method external_mean
python3 src/rank48.py --group total
python3 src/rank48.py --view omissions --group total --omit any
python3 src/switch48.py --group loss56
python3 src/switch48.py --view omissions --group total --omit any
python3 src/resilient48.py --group total
python3 src/resilient48.py --view omissions --group total --omit any
python3 src/paired48.py --view blend_summary --group transfer28
python3 src/paired48.py --group shared46 --method paired_year
python3 src/fold48.py --group total --method fold_excluded
python3 src/fold48.py --view followup --chip XMC2015_block_02 --target-rmse 0.2
python3 src/fold48.py --group seven --method fold_year
python3 src/guard48.py --group window02 --method guard_year
python3 src/guard48.py --group prior22 --method guard_year
python3 src/trim48.py --group focus6 --method trim_year
python3 src/trim48.py --group other8 --method trim_year
python3 src/local48.py --group focus3 --method local_year
python3 src/local48.py --group total --method local_window
python3 src/scale48.py --group prior22
python3 src/scale48.py --group prior14
python3 src/bridge48.py --group prior22
python3 src/bridge48.py --group XMC2015
python3 src/narrow48.py --group focus14
python3 src/narrow48.py --group total
python3 src/stable48.py --group focus22
python3 src/stable48.py --group total
python3 src/moment48.py --group focus28
python3 src/moment48.py --group total
python3 src/tail48.py --group focus17
python3 src/tail48.py --view diagnosis --group miss10
python3 src/center48.py --group focus20
python3 src/center48.py --view diagnosis --focus
python3 src/balance48.py
python3 src/balance48.py --view changes
python3 src/transfer48.py
python3 src/transfer48.py --view uno --chip OneBoard7
python3 src/precision48.py --view repeat --method staged --stop early
python3 src/precision48.py --view follow_uno --method distinct
python3 puf.py optimize --chip XMC2016 --budget 2000000 --owned 6 --reads 120
python3 src/portable48.py --view diagnosis
python3 src/portable48.py --view check --policy primary --stop early
python3 src/portable48.py --view lean_cost --stop all --format csv
```

The new interval CLI and research guide are in English. All experiment reports and validation plans have separate English and Korean editions. Some older CLI messages are in Korean. [The Korean guide](README.ko.md) retains the full experiment history and command examples.

## Latest results

[Balancing lower and upper misses at 48 boards](docs/en/equal48.md) · [Validation plan](docs/en/validation/EQUAL48_PLAN.md) · [Fixed sparse groups](results/equal48/history.csv) · [Team issue #3](https://github.com/Kowntaewook/sram-puf-cli/issues/3)

**At 48 paid boards, equal48 cut the maximum gap from 1.4950 to 1.0000 pp and mean width by 2.71%.** Against lower48 on the same stream 16 assignments it had 4,881 fewer lower misses and 5,192 fewer upper misses. Excess coverage rose by 0.0425 pp. Minimum coverage by stop was 96.1375% overall and 96.4269% in nonempty sparse cells. Cost, point estimates and alerts were unchanged.

The optional compact policy cut mean width by 3.29% and excess coverage by 0.0181 pp. Its maximum gap was 0.9975 pp, with 7,274 more lower misses and 2,986 fewer upper misses than lower48. Both policies reduced mean sparse gaps. The sparse maximum stayed at 0.6536 pp. These are new assignments of previously measured devices.

[Reducing lower misses with a fixed upper endpoint at 48 boards](docs/en/lower48.md) · [Validation plan](docs/en/validation/LOWER48_PLAN.md) · [Fixed sparse groups](results/lower48/history.csv) · [Team issue #2](https://github.com/Kowntaewook/sram-puf-cli/issues/2)

**On fresh assignments lower48 reduced lower misses by 16.89% and mean width by 1.55% at 48 paid boards.** It kept every risk48 upper endpoint, the estimates, costs and alerts. Sparse mean width fell by 2.52%. Minimum coverage across stopping decisions was 96.21% overall and 96.43% in nonempty sparse cells.

Among the 97 previously worse sparse cells, the gap shrank in 41, grew in 35 and tied in 21. Mean coverage at 48 boards rose by 0.0950 pp and the largest overall gap rose from 1.3225 to 1.3550 pp. This study reassigns existing devices. New hardware remains untested.

[Adjusting both interval margins using observed sparse-sample risk](docs/en/risk48.md) · [Evaluation plan](docs/en/validation/RISK48_PLAN.md) · [Per-cell results](results/risk48/conditions.csv) · [Team issue #1](https://github.com/Kowntaewook/sram-puf-cli/issues/1)

**On fresh assignments, risk48 reduced upper misses by 4.47% and the largest sparse gap by 7.44% compared with limit48.** At 48 paid boards the mean interval narrowed by 3.36% overall and 1.94% in sparse draws. Minimum observed coverage across stopping decisions was 96.1875% overall and 96.4705% in nonempty sparse cells. Cost, RMSE and alert decisions were unchanged.

Upper misses fell by 6,150 while lower misses rose by 11,659. Of 296 sparse cells, 97 had a larger gap. The evaluation reassigns existing devices. Performance on new hardware remains unverified.

[Reducing lower misses and the largest gap between the two tails](docs/en/limit48.md) · [Plan](docs/en/validation/LIMIT48_PLAN.md) · [Conditions](results/limit48/conditions.csv) · [Losses](results/limit48/losses.csv)

**On fresh assignments, limit48 reduced lower misses by 9.90% and the largest gap between the two miss rates by 63.30%.** Across 592 paid 48-board cells the gap fell from 3.5625 to 1.3075 pp. Mean width fell by 3.12% overall and by 2.43% on sparse draws. The minimum observed coverage by stopping decision was 96.025% overall and 96.473% on nonempty sparse subsets. The bill, RMSE and alarms matched within48.

Upper misses increased by 27,014. The maximum sparse gap rose from 0.7072 to 0.8487 pp. All windows contributed to development. This comparison tests new assignments of existing boards and does not establish performance on unseen devices.

[Balancing interval misses within each measurement condition](docs/en/within48.md) · [Plan](docs/en/validation/WITHIN48_PLAN.md) · [Prior 225 cells](results/within48/history.csv) · [Losses](results/within48/losses.csv)

**within48 narrowed intervals in all 592 cells at 48 boards.** On the same fresh assignments, mean width fell 9.10% overall and 6.92% on sparse draws versus sides48. Among 225 sparse cells with a previous increase in tail imbalance, the mean absolute gap fell from 0.2881 to 0.1783 pp. It shrank in 119 cells, grew in 71 and tied in 35.

Minimum coverage by stopping count was 96.10% overall and 96.40% on sparse draws. RMSE, cost and alarms stayed fixed. There were 2,482 fewer upper misses and 19,878 more lower misses. The mean gap grew in the separate group of 71 remaining sparse cells. These tests reuse existing boards.

[Balancing lower and upper misses at 48 boards](docs/en/sides48.md) · [Plan](docs/en/validation/SIDES48_PLAN.md) · [Tail imbalance](results/sides48/balance.csv) · [Losses](results/sides48/losses.csv)

**sides48 narrowed the interval in all 592 cells at 48 boards on fresh assignments.** Mean width fell 6.04% overall and 12.45% on sparse draws. Minimum coverage by stopping count was 96.23% overall and 96.14% on sparse draws. Cost, RMSE, and the 48-board alarm's 33.80% recall and 65.42% precision matched tailfit48 on the same assignments.

Pooled sparse coverage at 48 boards fell from 99.90% to 99.68%. The pooled gap between lower and upper miss rates shrank from 0.0745 to 0.0078 pp. Within individual sparse cells the gap rose in 225 of 296 cases. This test reused devices and records.

[Conditional margins and upper-limit misses at 48 boards](docs/en/tailfit48.md) · [Plan](docs/en/validation/TAILFIT48_PLAN.md) · [Sparse coverage](results/tailfit48/sparse.csv) · [Losses](results/tailfit48/losses.csv)

**tailfit48 narrowed all 592 cells at 48 boards on fresh draws.** Mean width fell 26.55%, from 0.40693 to 0.29891 pp, and mean coverage fell from 99.50% to 99.21%. The lowest coverage was 96.14% across stopping cells and 96.38% across those with sparse draws. Cost and point errors were unchanged. At 48 boards both methods retained 33.84% recall and 65.48% precision.

The rule recovered 45,167 of 54,175 historical upper losses. On fresh draws total upper misses fell 51.52%, while 128,369 draws became new lower misses. Mean coverage remains above 95%. The comparison reassigns measurements from the same devices. Transfer to new hardware remains unverified.

[Sparse coverage and lower misses](docs/en/recover48.md) · [Protocol](docs/en/validation/RECOVER48_PLAN.md) · [Coverage by count](results/recover48/sparse.csv) · [Alert performance](results/recover48/detector.csv)

**recover48 restored 62,725 of 62,726 previous lower misses.** On fresh assignments of the same boards, 48-board sparse coverage rose from 83.42% to 99.90%. Recall rose from 23.93% to 33.78% and precision from 57.27% to 65.36%. All 592 cells at 48 narrowed, by 20.86% on average. The schedule, 48-board cap and point errors stayed unchanged.

The lowest observed coverage was 96.13% across stopping cells and 96.59% across nonempty sparse stopping cells. Mean coverage at 48 rose to 99.50%, increasing excess coverage. This version uses a model trained on prior survey draws. Precision improved by just 0.19 percentage points on additional windows, and transfer to new devices remains open.

[48-board recall and upper misses](docs/en/recall48.md) · [Protocol](docs/en/validation/RECALL48_PLAN.md) · [Matched losses](results/recall48/losses.csv) · [Detector](results/recall48/detector.csv)

**recall48 restored all 37,894 earlier upper losses by removing the high-median upper cut.** On fresh assignments of the same devices, 48-board recall rose from 5.22% to 23.97%. Precision fell from 71.91% to 57.20%. Mean width at 48 fell 3.03% and coverage moved from 98.0315% to 97.9584%. All 1,789 stopping and 1,640 paid cells cleared 95% for observed coverage and adjusted lower bounds. Cost and RMSE were unchanged.

There were 62,726 new lower misses and 44 wider cells among the 592 at 48. In the separate subset where at most one of the top three devices was measured, coverage improved from 80.11% to 83.25% and remains below 95%.

[Independent alert and margin choices](docs/en/duet48.md) · [Protocol](docs/en/validation/DUET48_PLAN.md) · [48-board comparison](results/duet48/cohorts.csv) · [Losses](results/duet48/losses.csv)

**duet48 reduced mean width in all 592 paid 48-board cells on fresh assignments of the same devices.** The mean reduction at 48 was 4.25% and reached 10.41% in the 160 previously wider cells. All 1,789 decision and 1,640 paid cells cleared both 95% coverage checks at identical cost and RMSE. We recovered 7,842 of 7,871 historical cut losses. On fresh draws at 48, 8,320 hits were gained and 38,038 lost compared with gate48. Mean coverage fell from 98.1535% to 98.0280% and minimum coverage rose from 96.1350% to 96.3350%. Alert precision at 48 was 72.00% with 5.18% recall.

[Choosing the alert by measured board count](docs/en/gate48.md) · [Protocol](docs/en/validation/GATE48_PLAN.md) · [Results](results/gate48/summary.csv) · [Tradeoffs](results/gate48/tradeoffs.csv)

**gate48 shortened mean width from 0.83924 to 0.80243 pp (4.39%) at unchanged cost and RMSE.** On new assignments of the same devices, all 1,789 stopping and 1,640 paid cells cleared 95% observed coverage and adjusted lower bounds. Across 1,632 mixed paid cells, coverage fell from 98.169% to 98.111%. The rule applies alerts at 24, 30 and 36 boards and suppresses them at 48. Precision rose from 48.72% to 63.57% and recall fell from 51.51% to 49.93%. At 48, 160 cells got wider. Separate cuts on samples without a signal drove the average width reduction.

[Upper-tail sampling risk](docs/en/upper48.md) · [Protocol](docs/en/validation/UPPER48_PLAN.md) · [Results](results/upper48/) · [Alert performance](results/upper48/detector.csv)

**At identical cost and RMSE, upper48 shortened mean width by 9.77% across 1,632 mixed-frame paid cells.** All 1,789 reachable decisions and 1,640 paid cells on new assignments cleared both 95% observed coverage and adjusted lower limits. The two previous stop-24 misses recovered and all 2,240 previously wider rows are now at or below radius48. Alert precision dropped from 85.86% at 24 boards to 5.85% at 48. The comparison reuses existing devices.

### Earlier mixed-frame comparison

[Mixed and low-variance frames](docs/en/blend48.md) · [Protocol](docs/en/validation/BLEND48_PLAN.md) · [Results](results/blend48/) · [Six earlier misses](results/blend48/misses.csv)

**With unchanged RMSE and costs, blend48 shortened mean intervals by 6.10% on mix57, 34.06% on mix66 and 1.00% on M3.** These results use fresh assignments on the original windows, grouped by paid count. Including additional windows, all 1,789 reachable decision cells and 1,640 paid cells cleared both observed coverage and adjusted lower limits of 95% on fresh assignments. The replay recovered all six earlier lower-limit misses but two other stop-24 events missed the adjusted threshold. These checks reuse existing devices.

### Previous comparison

[Shorter intervals for the same budget](docs/en/radius48.md) · [Plan](docs/en/validation/RADIUS48_PLAN.md) · [Results](results/radius48/) · [Precision check](results/radius48/precision.csv)

**On the original 51 entries, radius48 reduced mean interval width by 20.39% with identical estimates and measurement counts.** In the first replay grouped by actual board count, mean coverage fell from 99.38% to 98.88%. On the 57-entry mix, width fell by 19.56% and mean coverage remained high at 99.31%. All reachable stop and paid counts cleared 95% observed coverage within the 48-board cap. Across 50 extra record combinations, six adjusted simulation lower limits fell below 95%. A separate higher-precision run cleared all 1,150 limits on the same hardware.

### Previous interval rule

[Current-sample confidence intervals](docs/en/flex48.md) · [Plan](docs/en/validation/FLEX48_PLAN.md) · [Results](results/flex48/)

**The previous 59.52% coverage rose to 98.62% on the same draws.** The new `flex48` CLI computes interval width from current measurements without a 345-position inventory. Both the earlier 51-entry frame and a 57-entry mix with 16 new entries passed all 288 stopping and 264 paid-count cells twice. Mean paid-count width on the earlier frame rose from 0.444 to 1.072 pp. Costs and point estimates matched grouped. Neither new source alone could test a 24-device stop.

[External validation with frozen estimators](docs/en/external51.md) · [Plan](docs/en/validation/EXTERNAL51_PLAN.md) · [Tables](results/external51/)

**Replication of block48 and quota48 remains open.** Neither new source (12 Nordic and 7 ESP32 devices) supplies the original 345-position mapping. We tested small-frame procedures separately. In a mixed sensitivity study with 51 entries, using the narrow radius passed only 55 of 288 stopping conditions in each stream. Costs averaged about 35 entries and 276 records within the 48-entry cap. These mixed results describe a changed sampling design.

[Sampling by chip number within each part](docs/en/block48.md) · [Plan](docs/en/validation/BLOCK48_PLAN.md) · [Tables](results/block48/)

**With the original chip numbering, block48 reduced mean RMSE from 0.127974 to 0.085540 pp at the same 41.24 boards and 294.72 records on average.** Mean width fell 31.52%. Both runs passed all 264 conditions grouped by actual board count. Observed absolute bias fell, though both current-only designs have zero design bias. Mean RMSE across original stop conditions beat lean48 by 4.40%. Natural RMSE remained 11.00% higher than lean48.

The design uses no historical scores at runtime. Its allocation table depends on dispersion in four windows of the same 345-board panel. Shuffling chip numbers within parts caused all 176 paid conditions to miss 95% coverage. The live CLI defaults to quota48. Select block48 only with the verified inventory order.

### Previous inventory study

[Estimating mismatch without board histories](docs/en/quota48.md) · [Plan](docs/en/validation/QUOTA48_PLAN.md) · [Tables](results/quota48/)

**quota48 used 41.24 boards and 294.72 records on average, with a 48-board cap and no board history at runtime.** All 264 conditions grouped by actual board count reached 95% observed coverage. The lowest was 97.22%. Across the 240 original nominal stop conditions, average width fell 44.05% and mean absolute bias fell 92.12% against lean48. Mean RMSE rose 43.02% to 0.127974 pp. All nine earlier joint losses on additional combinations had lower absolute bias and higher RMSE.

The first three boards determine the nominal size. The design needs a fixed inventory and uses a table based on dispersion from four windows of this same panel. The even control runs without that table. These results cover repeated sampling of the same 345 boards. A different lot would need its own validation.

### Previous comparison with a reduced history

[How much historical data does a repeat measurement need?](docs/en/lean48.md) · [Plan](docs/en/validation/LEAN48_PLAN.md) · [Tables](results/lean48/)

**Using 2,103 or 2,115 of 3,105 historical reads, lean48 reduced mean absolute bias by 23.13% and mean RMSE by 10.81% against native48 across 240 original-scale stop conditions.** Minimum coverage was 99.80%. Widths stayed fixed and current measurements averaged 46.18 boards and 309.54 reads, with a 48-board cap. Of 46 previously flagged conditions, 31 improved on both errors and 15 retained higher bias than native48 on the new draws.

This retrospective study requires matching the same 345 boards across disjoint recording windows. The roughly 32% reduction applies to archived records used by the estimator. Nine of 24 stop conditions in two new combinations had higher values of both errors. Coverage remains conservative.

### Previous original-scale comparison

[Estimation on the original measurement scale](docs/en/native48.md) · [Plan](docs/en/validation/NATIVE48_PLAN.md) · [Tables](results/native48/)

**Across 20 unscaled AuthentiMem windows, mean absolute bias at natural stopping fell from 0.23144 to 0.01266 pp and mean RMSE from 0.33630 to 0.08962 pp.** Against band48, RMSE fell in all 240 stop conditions and both errors fell in 194. Minimum coverage was 98.50%, 98.40% and 98.13% at 24, 36 and 48 boards. The rule retains interval width and averages 46.18 boards and 309.54 reads per run.

The comparison assumes nine existing reference records on each of the same 345 boards. It measures repeat sampling on a fixed panel. All six prior regressions improved on new simulated draws, with four joint gains on the corresponding original data. The report separates these results and documents the remaining bias increases.

### Previous calibration at low dispersion

[Variance at 36 boards and bias in the first nine records](docs/en/band48.md) · [Plan](docs/en/validation/BAND48_PLAN.md) · [Tables](results/band48/)

**At 36 boards, RMSE fell 28.81% and 33.86% below the joint fit on the original two windows held out of the new calibration.** Against order48 trained on the same single source, all 12 paired checks supported lower RMSE and five supported both error reductions. Interval widths, costs and the 48-board cap stayed fixed. All 55 supported stops exceeded 95% coverage in both replays.

On 400,000 additional ordinary assignments for 01–09, absolute bias fell from 0.034282 to 0.000115 pp. An advantage in absolute bias over selective48 remains uncertain. In 13 of 16 new record combinations on the same 345 simulated boards, both natural errors fell.

### Previous window transfer study

[Transferring the estimator to other records](docs/en/order48.md) · [Plan](docs/en/validation/ORDER48_PLAN.md) · [Tables](results/order48/)

**At 36 boards, RMSE fell from 0.107087 to 0.030576 pp when we trained on records 02–10 and evaluated on 11–19.** In the reverse direction it fell from 0.100106 to 0.032988 pp. Compared with align48 fitted on the same single window, absolute bias and RMSE fell across four window pairs for natural stopping and stops at 24 and 36.

The interval widths and measurement charges stayed fixed within the 48-board cap. Including separate checks for five sparse cells in the second replay, minimum coverage across 55 stops was 95.795%. The simulations rescaled dispersion on the same 345 devices. The previous joint model trained on both original windows had lower RMSE at 36 on those two windows.

### Earlier joint estimation study

[Estimation by stop and across all assignments](docs/en/align48.md) · [Plan](docs/en/validation/ALIGN48_PLAN.md) · [Results](results/align48/)

**We adjusted the point estimates at 24 and 36 while preserving costs and interval endpoints.** Across two new replays of 48 natural cases, mean absolute bias fell 11.82% and RMSE fell 2.22% against selective48. All 55 supported stops exceeded 95% coverage in each replay with a minimum of 95.845%.

The two simulated windows share devices. Early-window ordinary draws gave 15/16 and 7/8 hits at 36. The 6,000 separate conditional draws gave 98.12%. Four of six larger paired comparisons supported both error reductions. Training on the opposite window alone hurt performance at 36.

### Earlier 36-board correction

[Selection bias at a rare stop of 36 boards](docs/en/selective48.md) · [Plan](docs/en/validation/SELECTIVE48_PLAN.md) · [Results](results/selective48/)

**Extreme early values made a stop at 36 more likely.** On fresh assignments of the same boards, adjusting for selection in two simulated low-dispersion cases reduced mean absolute bias from 0.076461 to 0.003999 pp against drift48. RMSE fell from 0.106043 to 0.039674 pp and full width from 0.568824 to 0.380587 pp. Coverage was 98.30% and 97.40% on 3,000 conditional draws each.

All 55 supported stops exceeded 95% within the 48-board cap at unchanged cost. Ordinary assignments alone gave 11 hits in 12 draws in the first rare case. Mean absolute bias across 48 natural cases rose from 0.000340 to 0.000362 pp. Validation on new hardware remains open.

### Earlier M3 low-dispersion study

[Low-dispersion switch](docs/en/drift48.md) · [Validation plan](docs/en/validation/DRIFT48_PLAN.md) · [Tables](results/drift48/)

**The new CLI uses the reserved mean when board scores cluster tightly.** On M3 the previous correction estimated 3.970% against a 5.688% reference and every interval missed. On matched assignments, average absolute bias fell from 1.717765 to 0.000037 pp, RMSE from 1.717825 to 0.020962 pp and width from 1.23250 to 0.11118 pp.

Minimum coverage at 24 reached 98.63% on new assignments. The plan still used at most 36 boards including reservations and 37.16% fewer starts than fixed46. Every historical AuthentiMem assignment retained the previous estimate. Two rare 36-board cells on simulated distributions showed higher errors. M3 informed this rule and cannot reach stops of 36 or 48.

### First independent test

[Independent validation on 154 IoT-LAB M3 boards](docs/en/m3_48.md) · [Result tables](results/m3_48/)

**The frozen interval failed on this new device model.** Every assignment stopped at 24 boards. All eight evaluable conditions had 0% coverage for both robust and balanced. The other 16 stop cells were unreachable. Mean absolute bias and RMSE rose about 0.04% relative to robust. Intervals narrowed 1.00% but fell below the population mean.

The procedure used up to 36 devices including reservations and 37.16% fewer modeled startup cycles than fixed46. Equal-accuracy savings on M3 remain unproven. The earlier gains below describe the development data.

### Earlier external calibration

[Bounded corrections and interval width](docs/en/range48.md) · [Paired comparisons](results/range48/balance/aggregate.csv)

Across 200 natural stopping conditions, the follow-up `balanced` reduced mean absolute bias by 0.18% and mean RMSE by 0.29% relative to `robust`. Mean width fell from 1.1210 to 1.0747 pp at the same cost. Mean coverage moved from 98.69% to 98.40%. All 888 external stop cells and the unchanged 2,664 XMC cells reached 95% in pooled replay.

Both errors still rose in 29 conditions. With two compositions omitted, mean absolute bias remained 0.73% above `guard`. These results reuse recorded boards. Use `--balanced` for the follow-up and omit it for the first evaluation.

### Previous comparison

[Refitting the correction after removing chip groups](docs/en/robust48.md)

**The new calibration reduced average absolute bias by 0.43% and RMSE by 0.08% across 200 natural stopping conditions compared with natural.** On the same 56 cells with two training compositions omitted, the reductions were 2.59% and 0.165%. The 48-board cap, cost and interval widths stayed fixed. Minimum observed coverage across 3,456 pooled stop conditions was 95.778%.

Both errors rose in 56 of the 200 conditions. Under double omission, absolute bias remained 1.09% above the earlier guard baseline. These [paired results](results/robust48/followup/aggregate.csv) reuse recorded boards.

### Previous natural stopping comparison

[Natural stopping and bias at 48 chips](docs/en/natural48.md)

**At natural stopping, mean absolute bias fell 1.89% and mean RMSE fell 0.83% versus guard** on the same draws in 200 conditions. Both measures also improved at 48 chips. In the matched replay the number of joint losses to shrink fell from 145 to 62 of 600. The schedule, interval widths and costs stayed fixed. All 3,312 exact cells reached 95% observed coverage.

Bias increased in the last-stage double exclusions. These [comparisons](results/natural48/aggregate.csv) use recorded panels and new assignments. Performance on future chips remains untested.

### Previous middle-band comparison

[How much depends on middle20?](docs/en/pool48.md)

**The follow-up reduced mean absolute bias by 0.89% and mean RMSE by 0.49% across 600 external stop conditions versus shrink.** When both the evaluated composition and middle20 were removed from last-stage training, the two means fell by 0.83% and 0.27% over 168 conditions. All 3,264 pooled stop conditions exceeded 95% observed coverage within the 48-chip cap. Widths and measurement requests were unchanged.

Under natural stopping, absolute bias increased by 0.76% and RMSE fell by 0.43%. The [new replay](results/pool48/guard_aggregate.csv) uses the same recorded chips. The follow-up remains experimental.

### Previous composition holdouts

[Composition holdouts and signed corrections](docs/en/shrink48.md)

**All nine earlier losses at 0.2 pp and 36 chips improved on both metrics.** Against select, mean absolute bias fell 10.91% and mean RMSE fell 4.85% in those cells. The 192 leave-one-composition-out comparisons improved by 2.35% and 0.95%. All 3,216 exact cells reached 95% observed coverage without changing the cost or width. The maximum remained 48 chips.

The new CLI is experimental. Both errors rose in 158 of 552 external cells. Removing the middle20 fold from the summary reversed the average bias gain in the exclusion study. The same chips were reassigned. See the [paired results](results/shrink48/pairs.csv) and [repeat](results/shrink48/repeat.csv).

### Previous automatic selection study

[Automatic choice of the final correction](docs/en/select48.md)

**An observation-based choice reduced both mean errors on the original 408 external cells.** Against always applying the correction, absolute bias fell 0.26% and RMSE 0.45%. Against deferring at both flagged 36-chip stops the reductions were 0.87% and 0.39%. All 3,168 pooled exact stops reached 95% observed coverage within 48 chips. Measurements and interval widths stayed fixed.

The selector remains experimental. Of 35 earlier losses to taper, 33 recurred on new draws and 20 remained after selection. Both errors rose when we refit the selector while omitting one development composition at a time. All draws reused recorded chips.

### Previous asymmetric interval study

[Bias, variance and asymmetric intervals after stopping](docs/en/margin48.md)

**All 3,120 pooled stop cells covered the reference in at least 95% of assignments with at most 48 chips.** Relative to taper, XMC point estimates stayed fixed and intervals narrowed 2.50%. Across 456 AuthentiMem cells the mean interval narrowed 5.28%, mean absolute bias fell 0.68% and mean RMSE fell 0.53%. Mean coverage moved from 99.44% to 99.06%. Measurement costs stayed the same.

Of the 47 historical losses to joint, 44 recurred on new assignments and 19 remained after correction. Of the eight losses to partial, seven remained. Both errors rose against taper in 35 of 456 cells. These are repeated assignments of the same chips.

### Previous interval comparison

[Narrower intervals and external estimation errors](docs/en/taper48.md)

**The 48-chip schedule covered the reference mean in at least 95% of assignments in each of 3,072 pooled stop cells.** XMC intervals narrowed 6.00% at the same point estimate. Across 408 AuthentiMem cells, interval width fell 20.74%, mean absolute bias 1.21% and mean RMSE 0.69% against joint. Both errors fell in 21 of 31 previously flagged cases and rose together in none of those 31. Across the full external comparison they rose together in 47 cells. The same chips were reassigned.

In the fixed groups of 13, 7 and 11, losses on both metrics against the older references fell from 12 to 4, 5 to 0 and 11 to 8 on matched draws. External mean coverage fell from 99.92% to 99.42% with no additional measurement cost.

### Previous correction strength comparison

[Correction strength and paired errors](docs/en/joint48.md)

**All three XMC cases improved. On the same external assignments, joint losses fell from 24 to 13 against tilt_free in the fixed set of 25, and from 14 to 11 against partial in the fixed set of 15.** Across 176 complete XMC cells, mean absolute bias and RMSE fell 0.68% and 0.11%. Across 192 known external stop cells they fell 2.48% and 0.92%. With unchanged costs and widths under the 48-chip cap, all 3,024 pooled exact stop cells reached at least 95% observed coverage. These are new assignments on previously studied chips.

Use `--scaled` for the XMC confirmation. No complete XMC cell worsened on both metrics. Among 192 known external cells, 13 worsened on both relative to stable.

### Previous checks at rare stops

[Bias at rare stops and under changes in chip composition](docs/en/response48.md) fell alongside RMSE in both previous XMC losses and all 19 external losses against their immediate predecessors. Across 176 XMC cells mean absolute bias and RMSE fell 4.56% and 0.70%. Over the 192 known external stop cells they fell 4.46% and 0.86%. Removing 20 upper-band chips yielded a 13.26% reduction in absolute bias.

All 2,976 pooled stop cells exceeded 95% observed coverage with unchanged cost, width and a 48-chip cap. Both metrics rose in three XMC and 25 known external cells. Against the older partial estimator, 15 of the 19 external cells still lost on both metrics. These checks reuse previously studied chips.

### Previous composition checks

[Chip composition checks](docs/en/shift48.md) found lower variance and RMSE in all eight previous XMC regressions and lower absolute bias in seven. Across the 176 complete cells mean absolute bias fell 2.01% and RMSE fell 0.80%. Two new cells regressed on both measures.

On the external panel `tilt_free` uses no direct historical frequency inputs. Relative to `partial`, mean absolute bias and RMSE fell 26.80% and 15.97% over 192 stop cells. Seven of eight compositions improved on both averages. Bias rose after removing 20 chips scoring from 6% to below 9%. The cap of 48 chips, costs and interval widths were unchanged. Minimum observed coverage was 97.28% across 2,664 XMC cells and 99.17% externally. These exploratory checks reuse known chips.

### Previous variance study

[Variance and external validation](docs/en/variance48.md) found lower variance, absolute bias and RMSE in all 11 XMC2015 window 11 regressions and all 110 corresponding deletion cases. Across 176 complete cells mean absolute bias fell 5.89% and RMSE fell 1.97%. Both increased in eight cells.

Measurements were unchanged with at most 48 devices. Minimum observed coverage was 97.02% across 2,664 XMC stop cells and 98.50% across 72 external stop cells. The exploratory `partial` method uses historical score frequencies without manufacturer information. Against `adaptive` on the original external frame, mean width fell 5.65% under natural stopping frequencies and 28.93% under equal stop weights. Removing half the low scores preserved coverage but increased bias. These studies reuse known chips.

### Previous coverage study

[Coverage by stopping count](docs/en/strata48.md) exceeded 95% in all 2,664 XMC and 24 AuthentiMem stop cells. Measurements and costs were unchanged, with at most 48 devices. Mean absolute bias and RMSE fell 8.40% and 3.03% across 176 complete XMC cells. Both increased in 11 cells.

The adaptive external interval uses manufacturer totals and labels for reserved chips. Mean width fell 39.59% under ordinary assignment. Intervals widened at 24 and 36, leaving a 0.92% reduction with equal weight per stop cell. We reused known chips with fresh assignments. Coverage on a new device family remains untested.

### Previous residual correction study

In the [XMC follow-up](docs/en/residual48.md), **both errors fell in all four previous losses and all 40 corresponding refits**. Across 176 cells mean absolute bias fell 18.30% and mean RMSE fell 5.08%. Cost, interval width and the 48-board cap were unchanged. Minimum observed coverage was 97.28% across 1,760 deletions. Four cells in XMC2016 window 02 had higher errors on both measures.

**The early-window fallback failed on independent hardware.** On columns 2–10 of 345 [AuthentiMem](https://sourceforge.net/projects/authentimem/files/) chips, minimum coverage was 5.38%. A separate prespecified external estimator reached 98.16% minimum across targets as mean width rose from 0.4283 to 2.7060 pp. At the 0.4 pp target, coverage conditional on stopping at 24 was 75.18%.

### Previous estimator ranking study

[XMC estimator ranking](docs/en/rank48.md) raised the fraction of closer choices from **57.79% to 61.83%**. Both errors fell in 33 of 38 prior losses. Across 176 cells mean absolute bias fell 1.88% and mean RMSE fell 0.81%. The minimum observed coverage across 1,760 window deletions was 95.80%, with unchanged cost, width and 48-board cap. Both errors rose in four complete cells and 83 deletion cells. A separate early boot window failed at 2.86% minimum coverage. A post-hoc fallback to a shared estimator reached 99.58% minimum on new allocations from that same window.

### Previous automatic selection study

[Automatic XMC center selection](docs/en/switch48.md) lowered both errors in **46 of the previous 56 losses** against the regularized correction. Across 176 cells mean absolute bias fell **4.01%** and mean RMSE **0.83%**. All 1,760 missing-window cells reached at least **95.841%** observed coverage with the same widths, costs and 48-board cap. Compared with the older blend, both errors improved in 21 of the 56 and rose in 29. These are new allocations on two existing panels.

### Previous window deletion study

[XMC training-window deletion](docs/en/resilient48.md) refitted the candidate and control after dropping one source window at a time. Across 1,760 cells the candidate reduced mean absolute bias by **27.07%**, RMSE by **9.00%** and mean width by **1.28%**. Minimum observed coverage reached **95.651%** with the same costs and 48-board cap. With all windows available, both errors improved in 11/11 previous transfer losses and 4/7 shared losses. Transfer worsened on both errors in 56 other cells. This internal study redraws assignments on two existing panels.

### Previous paired comparison

[XMC transfer and shared error controls](docs/en/paired48.md) improved both errors in **28/28** previous transfer regressions and **39/46** shared regressions. Across 176 conditions the transfer blend reduced mean absolute bias, RMSE and width by **7.19%, 9.10% and 12.07%**. The shared fit reduced them by **4.92%, 0.46% and 1.18%**. Minimum pooled coverage was **95.566% and 95.188%**. Both kept the prior costs and 48-board cap. The blend still had 11 joint losses and was sensitive to missing training windows. These are repeated allocations on the same two panels.

### Previous transfer study

[XMC transfer across years](docs/en/fold48.md) reduced mean absolute bias by **66.35%** and RMSE by **40.25%** on the original 128 conditions after refitting with five coefficients on the other year. One of 176 cells missed 95% coverage. A separate replay with a wider radius at 0.2 pp reached **95.253%** minimum coverage but averaged 99.576%. With both years available, the shared rule improved both errors in six of seven earlier regressions and cut mean width by **2.71%**. Costs and the 48-board limit were unchanged. The two panels informed the design.

### Previous bias weighting study

The [XMC bias-weighted estimator](docs/en/guard48.md) reduced mean absolute bias, RMSE and width by **64.43%, 21.38% and 25.90%** versus the preceding shared year rule. Mean observed coverage fell from 98.496% to 97.187% with a pooled minimum of 95.229% across 176 cells. All 22 earlier problem cells improved on both errors versus local_year and 21 did versus trim_year. Costs and the 48-board ceiling were unchanged. Both years informed development. Omitting the evaluated year when refitting the center substantially increased both errors.

[XMC bounded deviations and predicted absolute error](docs/en/trim48.md) reduced mean absolute bias by **49.35%**, RMSE by **12.91%** and interval width by **11.15%** in the six previous regressions. Across all 176 cells per scope, mean widths fell **11.30%, 13.96% and 10.11%** at the same modeled cost and a maximum of 48 boards. Minimum pooled observed coverage was **95.32%**. Mean coverage was still 98.17–98.56%. Both years informed development and individual regressions remain.

### Previous adaptive interval study

[Adaptive XMC intervals](docs/en/local48.md) reduced mean absolute bias by **68.31%**, RMSE by **5.71%** and width by **9.12%** in the three XMC2016 window 11 year-exclusion cells. Across 176 cells per scope, full-fit, year-exclusion and window-exclusion widths fell by **11.60%, 8.58% and 8.37%** at unchanged modeled cost and a maximum of 48 boards. Minimum observed coverage was **95.33%**. Mean coverage still exceeded 98.5%, and six other cells in the earlier 14 had larger absolute bias. Both panels informed the design.

### Previous year-exclusion study

[XMC bias by year and interval calibration](docs/en/scale48.md) reduced mean absolute bias by **43.79%** and mean RMSE by **5.53%** across the earlier 14 year-exclusion cells. All 14 improved on RMSE and 11 improved on both measures. Full-fit, year-exclusion and window-exclusion widths fell by **20%, 25% and 27%**, respectively, at unchanged modeled cost and a maximum of 48 boards. Each scope reached at least 95% observed coverage in all 176 cells. The overall minimum was **95.31%**. Mean coverage still exceeded 98%, and both panels informed the design.

### Previous boot-window study

[XMC estimates for unseen boot windows](docs/en/bridge48.md) reduced mean absolute bias by **25.98%** and mean RMSE by **24.50%** in the 88 XMC2015 cells. For the earlier 22, both errors fell in every cell, averaging **39.38%** and **22.00%** reductions. The two groups share 13 cells. Across all 176 window exclusions, the lowest observed coverage was **99.274%**. Width, modeled measurement cost and the 48-board limit stayed fixed. Both errors rose in two XMC2015 window 02 cells. These are new random assignments on two previously studied panels.

### Previous interval-width study

[Narrower XMC intervals](docs/en/narrow48.md) cut width by **45%** at the same modeled acquisition cost and a maximum of 48 boards. On matched allocations, mean absolute bias fell **80.7%** and mean RMSE **27.7%** across 176 cells. RMSE improved in all cells. Both metrics improved in 160, including 13 of 14 previous regressions.

Minimum observed coverage was 97.57% for the full fit and 95.73% across year and window exclusions. The mean bias gap shrank, although holding out windows increased bias for XMC2015 relative to the previous window holdout. Development included both panels and their splits.

### Previous holdout study

[XMC holdout checks](docs/en/stable48.md) paired the new center with the previous one on identical allocations. Across 176 cells, mean absolute bias fell **42.7%** and mean RMSE **4.3%**. Of 22 previous regressions, 21 improved in absolute bias and 16 improved in both metrics. Across all cells, 14 worsened in both.

The lowest observed coverage was **99.02%** for the full fit and **98.64%** across holdout checks. Intervals remain conservative. Width and modeled cost matched the previous study, with at most 48 boards. Both panels informed development, so these checks measure sensitivity to removing a year or window on known data.

### Previous deterministic center

[A deterministic XMC interval center](docs/en/moment48.md) reduced absolute bias and RMSE together in all 28 prior regressions and all 72 stopping cells. In the 28, mean absolute bias fell **66.8%** and mean RMSE fell **52.3%**. Width fell 10% at the same modeled acquisition cost, with at most 48 boards.

All 176 checks exceeded 95% observed coverage. The lowest was 97.59%, so all exceeded the earlier tolerance ceiling as well. Absolute bias worsened in 22 checks. The model was fitted to these populations. Holding out an entire year or matching window increased bias substantially.

### Previous stop and tail adjustment

[Adjusting the center by stopping count and bit variation](docs/en/tail48.md) reduced mean absolute bias in all 17 flagged cells from **0.03082 to 0.01314 pp** on paired replays. Across 72 stops it fell by 19.4%, although 28 cells worsened and mean RMSE rose slightly. Mean overall width stayed at 1.137 pp with unchanged costs and a maximum of 48 boards.

The pooled Wilson tolerance test passed 68/72 ordinary stops, 72/72 after the six planned conditional checks, and 56/56 additional cells. The ten recovered cells still had observed coverage of 94.666–94.862%. These are repeat draws on known XMC boards.

### Previous weighted adjustment

[Weighted adjustment of the XMC interval center](docs/en/center48.md) reduced mean absolute bias across the 20 prior regressions from **0.03236 to 0.01459 pp**. All 24 overall cells improved relative to balanced. Mean width stayed at 1.137 pp and acquisition costs were unchanged within 48 boards. Coverage passed 67/72 ordinary stopping checks and 72/72 with six prespecified conditional samples. Absolute bias still increased in 17 individual stopping cells. The additional windows passed 46/56 overall checks.

### Earlier consecutive starts and UNO measurements

[Consecutive XMC starts](docs/en/balance48.md) passed 68/72 stopping checks in ordinary allocations. With separate samples for the six prespecified rare stops, the paired comparison improved from **57/72 to 72/72**. Coverage ranged from 94.758% to 95.233% under a 94.5–95.5% tolerance for the full Wilson interval. Mean width fell from 1.277 to 1.137 pp at unchanged acquisition cost within 48 boards. Absolute bias increased in 20 of 24 overall cells.

[UNO without temperature labels](results/balance48/exact.csv) passed **14/14** simulated checks. Reading all nine records on five randomly selected boards used 45 records, down from 47. Full pair calculations rose from 88 to 180. Exactly 240 of 252 possible samples covered in each frame. The same data informed tuning, and permutations share outcomes.

### Previous schedules

The [shared XMC audit](docs/en/transfer48.md) passed all 24 exact stopping checks across the two spaced-record campaigns, including a predeclared separate replay for one rare 2015 condition. The ordinary subset alone passed 23/24. Mean width fell from 1.674 to 0.869 pp in 2016 and from 1.495 to 0.885 pp in 2015 at the same acquisition cost as the previous staged audit. The result is specific to that schedule. A separate follow-up for consecutive starts passed 55 of 72 exact checks.

[UNO screening](results/transfer48/uno.csv) reached 95.13% coverage when one board's unusual reading moved from position 2 to 7, up from 59.78%. The mean was 45.94 records across ten boards. With wrong labels across every board, the separate [47-record design](results/transfer48/blind.csv) reached 95.17%. Choose the schedule before acquisition. Both years and the UNO panels informed development.

## Earlier findings

**The same XMC2016 records support narrower intervals.** In [eight million new allocations](results/precision48/repeat.csv), a stop-dependent audit reduced mean width from 2.701 to 1.674 pp at the same acquisition cost. It passed all four overall and all four early checks, and 11 of 12 exact stopping checks. At 0.5 pp and 48 boards the Wilson lower bound was 94.4899%. A fixed 512 draws gave 0.909 pp width in a separate comparison but passed only 6 of 12 exact checks. The stop-dependent rule also missed three of four early checks on XMC2015. [Methods and limitations](docs/en/precision48.md)

**The temperature schedule matters.** On ten Arduino UNO boards, reserving the coldest two records and sampling distinct pairs raised coverage from 90.79% to 95.31% while reducing width from 5.36 to 2.07 pp. Moving the unusual record outside the cold anchors in a synthetic permutation reduced coverage to 69.23%. [Temperature comparisons](results/precision48/follow_uno.csv)

**Calibration can fail across years.** With eight random board-pair draws from XMC2016, the interval calibrated on XMC2015 covered the reference in **81.32%** of 600,000 trials. In a diagnostic replay, replacing the width alone recovered 85.33%, while replacing the center alone recovered 93.95%. Most missed intervals sat below the reference. [Paired diagnostic](results/portable48/diagnosis.csv)

**The revised procedure needs no calibration table from the measured panel.** It keeps the original point estimate and stopping rule. A separate audit uses the frame size and the acquisition schedule to choose a measurement plan. The union of the two plans uses at most 48 distinct boards.

| Procedure on previously studied frames | Overall checks passed | Early-stop checks passed | Mean interval width, pp |
|---|---:|---:|---:|
| Earlier 46-board, seven-position audit | 28/28 | 23/28 | 0.290 |
| Revised primary procedure | 28/28 | 28/28 | 0.659 |
| First lower-cost procedure | 28/28 | 27/28 | 0.702 |

Each check requires the 95% Wilson interval for simulated coverage to fall entirely within **94.5–95.5%**. A pass can have coverage below 95%. The 28 cells combine seven frames with four stopping targets. Five frames share the same TalTech chips. The primary procedure passed 35 of 43 observed checks when split by exact stopping count. [Coverage and uncertainty](results/portable48/check.csv) · [Cost accounting](results/portable48/check_cost.csv)

**Lower cost came with wider intervals.** After the 30-board audit missed the strictest XMC target, we reserved 36 boards for that setting. A fresh XMC2016 replay passed all four overall and all four early-stop checks. Across targets, the modeled mean additional cost fell from ₩503,136 to ₩63,840 (87.31%), and total cost fell by 22.71%. Mean interval width grew from 0.91 to 2.70 percentage points. Only five of twelve exact-stop checks passed. [XMC results](results/portable48/lean.csv) · [XMC costs](results/portable48/lean_cost.csv)

**Transfer remains an open question.** The first locked test on two new Arduino UNO panels missed the criterion. Before the cold-anchor study, the 8- and 10-board room-temperature panels passed a revised test, while the temperature sweep still failed. These panels are too small to test stopping after 24 or 36 boards. The revised results are replications on known hardware. [External test](results/portable48/external.csv) · [Earlier follow-up](results/portable48/check_small.csv)

## Choose an analysis

| Research question | Command or reference |
|---|---|
| How should 144 reads be distributed? | `python3 puf.py compare --all-windows` and [exact MSE](METHODS.md) |
| What fits a given budget in KRW? | `python3 puf.py optimize --help` and [cost assumptions](cost_inputs.json) |
| How much does the first boot matter? | `python3 puf.py bias` |
| When does the sequential rule stop? | `python3 puf.py adaptive --chip XMC2016 --target-rmse 0.4` |
| How does point correction behave? | `python3 puf.py correct --scores examples/xmc2016_scores.json --reference 101` |
| What happens under shifts and held-out hardware? | [TalTech](docs/en/taltech.md), [rule ablation](docs/en/compact.md), [transfer](docs/en/residual.md) |
| How do stopping, uncertainty and cost interact? | [Efficiency](docs/en/efficiency.md), [original intervals](docs/en/intervals.md), [48-board comparison](docs/en/budget48.md), [same-panel calibration](docs/en/conditional48.md) |
| How do I plan a new audit or calculate an interval? | [English protocol and CLI reference](docs/en/portable48.md) |

The 144-read fixed-design study and the 48-board interval study use different constraints. Under 144 balanced reads, the best observed allocation was 72 boards × 2 dates for STM32 and 48 boards × 3 cycles in both primary XMC windows. The choice depends on the available frame and window.

## Reproduce the research

```sh
python3 -BS -m unittest discover -s tests -p test_portable48.py
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m unittest discover -s tests
```

The [audit report](docs/en/portable48.md#reproduction) lists the simulation commands, input hash and replay seeds. NumPy is required for simulations, a C++17 compiler for rare-event replay, and Matplotlib for the older figures. The [experiment index](docs/en/README.md) links to the earlier commands. Rebuilding results overwrites corresponding tables. The repository contains derived counts and study outputs. Raw memory dumps are excluded.

### Optional reconstruction from source recordings

The bundled aggregates are sufficient for the historical STM32 and XMC replays. To reconstruct them from raw recordings, review the data providers' terms and allow about 4.8 GB of downloads. The commands require network access, `curl` and `cat`. Use the environment above.

```sh
.venv/bin/python src/prepare.py --download
.venv/bin/python src/check_raw.py
.venv/bin/python src/reduce_xmc.py --year 2015 --download
.venv/bin/python src/reduce_xmc.py --year 2016 --download
```

The earlier STM32 check matched the published MD5 digest and counted 93,262,192 differences. Direct address comparisons and bit-frequency reconstruction agreed on all 84 boards. XMC archive segments were verified by SHA-256. Use `--raw` with `src/reduce_xmc.py` for an existing directory of binary files. The [TalTech report](docs/en/taltech.md) and [UNO replay](docs/en/portable48.md#reproduction) describe the separate inputs for those studies.

## Data and attribution

- [Vinagrero et al., Scientific Data (2023)](https://doi.org/10.1038/s41597-023-02225-9) · [STM32 dataset](https://doi.org/10.5281/zenodo.7529513) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- [Wilde, CS2 (2017)](https://doi.org/10.1145/3031836.3031839) · [TUM XMC4500 campaigns](https://www.ce.cit.tum.de/en/eisec/mitarbeiter/florian-wilde/publication-downloads/)
- [Ul Abideen et al.](https://doi.org/10.1109/MDAT.2023.3322621) · [TalTech SRAM PUF measurements](https://github.com/Centre-for-Hardware-Security/TALTECH-PUF/tree/73ad07da9b7459c562111cca17737d14a509f3ce)
- [Pratihar et al., The SRAM PUF Calibration Chronicles](https://github.com/SEAL-IIT-KGP/The-SRAM-PUF-Calibration-Chronicles) · Arduino UNO measurements

All cost estimates and interpretations are from this reanalysis. The data providers did not review these conclusions.
