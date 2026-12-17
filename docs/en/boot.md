# First-boot selection and early stopping across boards

[Experiment reports](README.md) · [Korean edition](../ko/boot.md)

If two power-ups disagree at 4 of the same 100 memory locations, the mismatch rate for that pair is 4%. We ask how accurately a subset of the records can recover the average across all boards and pairs. Early stopping means skipping the next group of boards. The number of physical boots per board stays fixed.

## Results for 2016

The mean over all 101 records on 143 XMC4500 boards was 3.8842%. We simulated 50,000 random board samples with three records per board for analysis. The table uses seed 20261216 and a target root mean squared error (RMSE) of 0.4 percentage points (pp). Costs are in Korean won (KRW).

| First candidate boot | Stopping rule | Mean boards | Mean error (pp) | SD (pp) | RMSE (pp) | Absolute error above 0.4 pp | Mean cost (KRW) |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | Fixed at 48 | 48.00 | +0.3813 | 0.2817 | 0.4741 | 44.28% | 1,985,529 |
| 2 | Fixed at 48 | 48.00 | +0.2325 | 0.2775 | 0.3620 | 26.14% | 1,985,529 |
| 2 | Fixed at 36 | 36.00 | +0.2332 | 0.3284 | 0.4028 | 28.38% | 1,483,637 |
| 2 | Standard error only | 32.79 | +0.1490 | 0.3097 | 0.3437 | 21.69% | 1,355,611 |
| 2 | Include 2015 bias | 33.70 | +0.1473 | 0.3103 | 0.3435 | 21.54% | 1,393,165 |

- **Changing the first record.** For the first two rows, theoretical RMSE fell 23.71%, from 0.4726 to 0.3605 pp. Finite simulation runs account for the small differences from the table.
- **Stopping early.** The last row used 29.79% fewer boards on average than the second row. Mean error fell while the standard deviation increased. A tendency to stop at smaller estimates may offset part of the positive bias.
- **Including historical bias.** The last rule used 0.91 more boards on average than the standard-error rule. The MSE difference of −0.000109 pp² was smaller in magnitude than its Monte Carlo standard error of 0.000152 pp². The evidence for an accuracy gain is weak.
- **Missing the target.** With historical bias and a 0.4 pp target, 66.98% stopped early and 17.20% of all trials still missed the stopping threshold at 48 boards. At 0.2 pp, 21.78% stopped early, overall RMSE was 0.3608 pp and 57.46% of absolute errors exceeded the target.

## Replacing the first record in a fixed design

Following the [data processing method](../../METHODS.md), we averaged all 5,050 pairs of 101 records over every board in each year. Both schedules use the same reference μ within a year, 4.0831% for 144 boards in 2015 and 3.8842% for 143 boards in 2016.

- `spread` uses boots 1, 14, 26, 39, 51, 64, 76, 89 and 101.
- `no_first` replaces boot 1 with boot 2. Only boards assigned that position change records.

Let μ₉ be the average over all boards and the 36 pairs of candidate boots. The fixed design is unbiased for μ₉, so its bias against the 101-boot reference is b = μ₉ − μ. The `bias` command computes √(RMSE₉² + b²). For 48 boards × 3 records, the change was 0.4109 → 0.2533 pp in 2015 and 0.4726 → 0.3605 pp in 2016. The three designs with 16 boards × 9 records coincide, leaving 16 distinct designs per year among 18 rows with a fixed budget of 144 records.

## Stopping and scoring

1. Draw 48 boards without replacement for each year. Randomly permute the nine positions once and repeat the [balanced 12-board schedule](../../results/base_blocks.csv) four times. Every block uses each of the 36 pairs once. Both candidate sets, all policies and all targets share the same order.
2. Average the three pairwise mismatch rates from each board’s three records into one score. Use the mean of the first n scores as the estimate. Compute their sample standard deviation s at 24, 36 and 48 boards.
3. `adaptive` stops at the first checkpoint where √(s²/n + bₚ²) is at most the target. The bias bₚ comes from **the same candidate set in the other year** and enters only the stopping rule. `se_only` sets bₚ to zero. Both rules stop at 48 even if the threshold remains unmet. `fixed24`, `fixed36` and `fixed48` ignore the observed values.
4. The stopping function sees only the prefix and has no access to the evaluation year’s μ. We compute the remaining scores for fixed controls on the same draw. Let e be the stopped mean minus μ. RMSE = √mean(e²), mean error = mean(e), and SD = √mean((e − mean(e))²). Adaptive results use these observed errors directly.
5. `n24`, `n36` and `n48` count trials by stopping size. The denominator for `early_stop_pct`, `cap_unmet_pct` and `abs_exceed_pct` is all trials. These measure stopping before 48, missing the threshold at 48 and exceeding the target in absolute error, respectively. `rmse_within_target` compares the overall RMSE with the target.
6. For each draw, subtract the control’s squared error from the adaptive squared error. `delta_mse_vs_*` is the mean paired difference. `mcse_vs_*` is its sample SD divided by the square root of the number of trials. Both are in pp² and quantify variation from resampling only.

## Interpretation and reproduction

- Using 2015 bias to evaluate 2016 follows time order. The reverse direction is a sensitivity analysis. The years share some boards and both informed earlier exploration, limiting claims about independent devices.
- The first boot is the first recorded one. Its manufacturing history and the environmental causes of differences are unknown. The stopping score approximates uncertainty and omits some effects of balanced assignment, sampling without replacement and repeated checks. The target gives neither an error bound nor a confidence interval.
- The [base cost model](cost.md) assumes sequential purchases. At n boards, we analyze 3n records and perform 101n physical reads. Costs at 24, 36 and 48 boards are weighted by stopping frequency. Buying 48 boards up front removes the purchase savings. Preparing historical data is outside the model.
- From the [public aggregates](../../data/xmc/), `src/export_boot.py` writes mismatch counts for 36 pairs and 8 replacements per board to `boot_pairs.csv`. The numbers in `pos` and `repl` are one-based candidate positions. No original SRAM patterns are stored.

```sh
python3 puf.py bias --all-designs --format csv
python3 puf.py adaptive --chip XMC2016 --target-rmse 0.4 --trials 50000 --seed 20261216
python3 puf.py adaptive --chip XMC2016 --target-rmse 0.2 --trials 50000 --format json
```

In the [full reproduction environment](../../README.md#reproduce-the-research), run `python src/export_boot.py` to regenerate [32 fixed-design rows](../../results/boot_bias.csv) and [80 adaptive and control rows](../../results/adaptive.csv). The experiment covers targets of 0.2, 0.3, 0.4 and 0.5 pp, both years, two candidate sets and five stopping rules.
