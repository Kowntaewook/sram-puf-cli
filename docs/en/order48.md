# Why the 36-board correction failed on a different recording window

[Korean edition](../ko/order48.md) · [Plan and supplement](validation/ORDER48_PLAN.md) · [Earlier comparison](align48.md) · [Tables](../../results/order48/) · [Method](../../METHODS.md)

**With records 02–10 as the only training window, RMSE at 36 fell from 0.107087 to 0.030576 pp on records 11–19.** Reversing the roles reduced RMSE from 0.100106 to 0.032988 pp. We compare order48 with align48 fitted on the same single window. Both use the same observations, endpoints and costs.

## Why the earlier prediction moved

We reproduced the [previous confirmation rows](../../results/align48/holdout.csv) at seed 31007001. Training on 02–10 and testing on 11–19 gave signed bias +0.104406 pp and RMSE 0.107376 pp. Reversing the roles gave −0.097531 and 0.099815 pp. Squared bias accounted for 94.54% and 95.48% of MSE. The rule was active in 2,989 and 2,999 of 3,000 draws respectively.

The [additive breakdown](../../results/order48/diagnosis.csv) holds the fitted coefficients fixed and compares the contributions on each window. In the forward direction, the largest full-score term grew from +0.410819 to +0.546333 pp, a shift of +0.135514 pp. In reverse, the largest full-score and extreme triple terms changed by −0.078902 and −0.080096 pp. The discrepancy term offset +0.048053 pp. Clipping contributed only −0.005869 and +0.001906 pp on the two targets. These are accounting contributions. The features are correlated.

The old model learned directly from rare assignments in which one or two unusual boards made the first precision check fail. The new estimator learns from ordinary subsets of the source window. It uses ordered board means, minima and maxima over the 36 recorded pair scores. At 36 it sets aside the influential slots for the point calculation and uses weights for the remaining count. At 24 it uses all 36 paid scores. The reference is still the mean across the complete frame. The existing interval uses the full reservation.

## Disjoint training and test records at 36

The [matched table](../../results/order48/precision.csv) compares the earlier single-window estimate with order48. Errors are in percentage points. The first two rows pool two fresh assignment streams. The last two rows probe shifted recording windows with a separate seed.

| Training | Test | Conditional draws | Absolute bias | RMSE | Coverage |
|---|---|---:|---:|---:|---:|
| 02–10 | 11–19 | 6,000 | 0.103784 → 0.001628 | 0.107087 → 0.030576 | 97.783% |
| 11–19 | 02–10 | 6,000 | 0.097996 → 0.001779 | 0.100106 → 0.032988 | 98.317% |
| 02–10 | 12–20 | 3,000 | 0.121701 → 0.001911 | 0.125954 → 0.029791 | 98.000% |
| 11–19 | 01–09 | 3,000 | 0.171622 → 0.028616 | 0.179552 → 0.043802 | 98.900% |

All [12 paired comparisons](../../results/order48/paired.csv) supported reductions in both errors under the prespecified normal approximation with multiplicity correction. Each of four record pairings contributes natural stopping, 24 and 36. Natural comparisons use 40,000 ordinary assignments per original target and 20,000 per shifted target. Conditional draws never affect natural estimates. Each replay of the ten shift and reflection tests also reduced both errors against the single-window fit.

## Cost and coverage

| Stop | Cells | Absolute bias (pp) | RMSE (pp) | Unchanged width (pp) | Minimum coverage |
|---:|---:|---:|---:|---:|---:|
| 24 | 45 | 0.005575 → 0.005290 | 0.047596 → 0.046947 | 0.270805 | 95.795% |
| 36 | 6 | 0.172776 → 0.139714 | 0.177524 → 0.153586 | 0.882495 | 97.633% |
| 48 | 4 | 0.095794 → 0.095794 | 0.105322 → 0.105322 | 0.575997 | 98.930% |

We averaged cells equally within each replay and then averaged the two replays, using the supplemented second summary. Across 55 cells mean absolute bias fell 12.64% and RMSE 4.76%. Across 48 natural cases they fell 38.75% and 1.28%. Four stop cells changed in the full comparison. The other 51 retained their estimates.

- The first replay cleared 95% in all 55 supported cells. The second cleared 50 of 50. Five single-spike cells each had 2,990/2,990 hits, short of the 3,000 threshold. A [separate draw](../../results/order48/supplement.csv) gave 3,000/3,000 for each. The five checks share assignments. The `completed` summary keeps the 50 supported cells and adds these five. The simultaneous one-sided Wilson lower minima were 95.440% and 95.330%.
- The first target window 02–10 reached 36 only 24 and 13 times in ordinary draws. Every one covered, while the older replay gave 7/8. See [all raw counts](../../results/order48/cells.csv). Predictions and widths at 48 were unchanged. The 0.2 pp target still needs 36 boards and 324 records at either early stop. All schedules stay within 48 including paid reservations, with no added readings.
- The historical routing checks and M3 spread bounds still apply. We retained the archived 3,552 historical cells and M3 invoices, including the modeled 37.16% reduction in starts against fixed46. M3 reaches only the 24-board stop. Equal-accuracy monetary savings remain unverified.

## Limits and ablations

The old joint fit trained on both original windows still had lower 36-board RMSE there, 0.018937 and 0.019533 pp respectively. On 01–09, natural absolute bias remained 0.034368 pp versus 0.000384 pp for selective48. In the [component comparison](../../results/order48/ablation.csv), using only ordered means raised 36-board RMSE on all four windows. Keeping all influential rows hurt three windows but improved 01–09 from 0.043802 to 0.031526 pp.

All comparisons reuse 345 devices. Each window was compressed to between-board SD 0.50 pp about its own reference. The two additional windows each share eight records with an earlier target window. The final weights were fitted separately. The gates, fallback and prior exploration used both original windows. This measures transfer of a last-stage correction within one dataset. New hardware and unmodified field distributions require separate evidence.

## Reproduction

The standard-library CLI accepts `--fit early` for training on 02–10 or `--fit late` for 11–19. Select the source before reading target data. In tables, single and joint refer to the two align48 fits.

```sh
python3 -BS src/order48.py --phase completed --method order48
python3 -BS src/order48.py --view precision --stop 36
python3 -BS src/order48.py --view paired
python3 -BS src/order48.py --view diagnosis
python3 -BS src/order48.py --view ablation --stop 36
python3 -BS src/order48.py --view supplement --method order48
python3 -BS src/order48.py --scope external --fit early --input examples/center48.json --total 345 --target-rmse 0.5 --stop 24 --format json
```

To rebuild, follow the [AuthentiMem](range48.md) and [M3](m3_48.md) instructions. The research dependencies are required. The first command can be skipped when using the frozen weights.

```sh
python3 src/order48_fit.py --auth raw/authentimem/data.mat
python3 src/order48_study.py --m3 raw/m3 --auth raw/authentimem/data.mat
python3 -m unittest discover -s tests -p 'test_order48.py'
```
