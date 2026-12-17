# Adjusting estimates at 24 boards and comparing two error metrics

[Experiment reports](README.md) · [Korean edition](../ko/early.md)

**On the 340 reference transformations, RMSE losses to midpoint fell from 17 to 0 and exceedance losses from 23 to 7.** All 29 earlier conditions retained lower RMSE than midpoint. Against the preceding method, 9 of those 29 had higher RMSE and 1 had higher exceedance.

[Plan](validation/EARLY_PLAN.md) · [64 conditions](../../results/early/focus.csv) · [Causes](../../results/early/causes.csv) · [Summary](../../results/early/summary.csv) · [Resolved and new losses](../../results/early/transitions.csv)

## Fixed comparison sets

We compared the [previous schedule adjustment](joint.md) `joint` with [midpoint](guard.md). Each combination of panel, reference, transformation and target in the main run defines one condition. RMSE uses percentage points (pp). Exceedance is the percentage of trials with absolute error **strictly above** target. Averages weight conditions equally. Two zero rates count as a tie.

- The **17 RMSE and 23 rate losses** overlap in P6 reflection and upper expansion, both at 0.2 pp, leaving 38 distinct conditions. The older `joint.py --view exceed23` list belongs to an earlier comparison and shares just 11 cases with these 23.
- The **earlier 29** combine the previous 7 and 22. Three overlap with the current rate losses, namely doubled-SD P6 at 0.2 and 0.4 pp and RF m2_b lower expansion at 0.3 pp. The three lists cover 64 conditions. Membership remains fixed across seeds.
- Preservation requires lower RMSE than midpoint in each of the 29. We separately track changes against the previous adjustment and losses elsewhere. The estimator receives no panel or transform label, condition list or full reference.

## Causes

On paired board and position assignments, we summed differences in squared error by stopping size and previous branch and divided by the full trial count per condition. For rates we counted new exceedances minus resolved ones. The [condition table](../../results/early/focus.csv) joins tied branches with `|`. Attribution locates losses. Separate controls test the effect of changing a calculation.

| Largest contributor to RMSE loss | Conditions | Count |
|---|---|---:|
| Central scores `central` | P6 upper expansion, P6 upper expansion of chip means and RF m4_b light tails, 4 targets each | 12 |
| Schedule-based adjustment `scheduled` | P6 reflection at 4 targets and P6 SD × 1.05 at 0.4 pp | 5 |

The 23 rate losses comprised 11 RF m2_b, 4 RF m4_a, 6 P6 and 2 XMC2016 cases. Twelve exceeded midpoint by one event. Across all three earlier seeds, 16 fixed RMSE losses and 5 fixed rate losses persisted.

- **Underestimation on XMC2016 accounted for most of the increase.** Two `chip_light` conditions contributed 2.134 pp (86.2%) of the summed 2.476 pp increase. All 3,223 new events at 0.4 pp and 310 at 0.5 pp were underestimates at 24 boards. The rule resolved 2,781 and 185 events respectively. At 0.4 pp the central and mixed calculations created 1,584 and 817 events.
- **Weak position evidence still raised RF estimates.** A wide sample could retain the old `round` adjustment even when the assigned position disagreed with the rank leader. All 15 previous exceedances on reflected RF m4_a at 0.4 pp were overestimates from this branch. The revision removed all 15 and created 2 on different assignments. Midpoint had a zero rate.
- **Some capped P6 moves remained too large.** At 0.2 pp the previous `capped` branch added a net 1, 1 and 2 exceedances on `heavy`, `lower` and `reverse`. Targets and transformations reuse assignments, so these events are dependent.

## Revised adjustment

The [revision](../../src/early_adjustment.py) applies only at 24 boards with a schedule and nine-position reference. It requires no extra measurements. Strong upper-tail correction, skips outside the observed range, stops at 36 or 48, the 101-boot reference and scores-only mode remain unchanged.

1. **Central weighting.** Below a total range of 3.5 historical XMC2015 IQRs, compute the ratio of sample IQR to range. A small ratio weakens the old central adjustment and incorporates scores ranked 5–8 from each end and a mean trimmed by four observations per side. Above 0.625, gradually move toward the average of the sample mean and midrange.
2. **Schedule check.** Check whether the designated position is the unique rank leader. Use the median difference between its eight boards and the other 16, within-group spread and both tail lengths to set the move. Require stronger rank separation for long right tails. A long lower tail and a large group difference support an adjustment for underestimation.
3. **Movement limit.** Start at 0.75 SE and allow up to 0.25 pp extra based on width, asymmetry and group separation. Return to the default estimate if the candidate leaves the observed range. The `body` control changes only the default and keeps the previous position move where feasible.

## Main results

| 340 synthetic conditions | Mean RMSE (pp) | Mean exceedance | RMSE losses vs midpoint | Rate losses vs midpoint |
|---|---:|---:|---:|---:|
| Midpoint `midpoint` | 0.111816 | 3.8356% | — | — |
| Previous `joint` | 0.101181 | 2.8078% | 17 | 23 |
| Default change only `body` | 0.100808 | 2.8062% | 4 | 21 |
| Revision `early` | **0.099866** | **2.6945%** | **0** | **7** |

Against midpoint, 164 conditions improved both metrics, 169 lowered RMSE and tied on rate, and 7 lowered RMSE but raised the rate. Against **the previous method**, RMSE recorded 245 wins, 40 ties and 55 losses. Rates recorded 90 wins, 230 ties and 20 losses. Seven lost on both. On XMC2016 `heavy` at 0.3 pp, RMSE rose from 0.167021 to 0.171675 pp and exceedance from 10.15% to 11.25%.

| Fixed list | Mean RMSE (pp), previous → revision | Mean rate, previous → revision | RMSE wins · ties · losses vs previous | Rate wins · ties · losses vs previous |
|---|---:|---:|---:|---:|
| 17 RMSE losses | 0.055634 → 0.055046 | 0.0729% → 0.0694% | 17·0·0 | 3·14·0 |
| 23 rate losses | 0.084182 → 0.080724 | 0.7639% → 0.4565% | 22·0·1 | 21·2·0 |
| 38 distinct conditions | 0.073325 → 0.070996 | 0.4942% → 0.3074% | 37·0·1 | 22·16·0 |
| Earlier 29 | 0.081814 → 0.081628 | 1.1104% → 1.0959% | 20·0·9 | 10·18·1 |

For the earlier 29, midpoint averaged 0.084348 pp and 1.1972%. The revision beat its rate in 9, tied in 18 and lost in 2. Only P6 at SD × 1.5 and target 0.2 pp lost both metrics against the previous method, from 0.070763 to 0.070785 pp and 0.44% to 0.46%. All 29 also beat the earlier comparator `balanced` on RMSE.

XMC2016 `chip_light` at 0.4 pp fell from 8.768% to 4.384%, resolving 2,319 events and adding 127. At 0.5 pp the rate fell from 4.01% to 1.68%. Under the additional `check` seed these changes were 8.796% → 4.436% and 3.840% → 1.542%.

## Remaining rate losses

Of the fixed 23, **3 beat midpoint and 14 tied**. Six losses persisted and one appeared. The table lists all seven among the 340.

| Panel and transform | Target (pp) | Trials | Rate, midpoint → revision | Net extra vs midpoint | Status |
|---|---:|---:|---:|---:|---|
| RF m2_a, SD × 1.05 | 0.3 | 10,000 | 0.02% → 0.03% | 1 | New |
| RF m2_b, bimodal | 0.3 | 10,000 | 0.01% → 0.02% | 1 | Persistent |
| RF m4_a, reflected | 0.3 | 10,000 | 0.03% → 0.05% | 2 | Persistent |
| RF m4_a, reflected | 0.4 | 50,000 | 0% → 0.004% | 2 | Persistent |
| P6, expanded lower tail | 0.2 | 10,000 | 0% → 0.01% | 1 | Persistent |
| P6, SD × 2 | 0.2 | 10,000 | 3.52% → 3.53% | 1 | Persistent |
| P6, SD × 2 | 0.4 | 50,000 | 0% → 0.002% | 1 | Persistent |

All seven differences were within 1.96 paired Monte Carlo standard errors (MCSEs). At doubled-SD P6 and target 0.2 pp, 29 events disappeared and 30 appeared. A small net increase cannot establish equal risk. Across the separate **32 original conditions**, all RMSEs beat midpoint and only P6 at 0.2 pp had a higher rate, by one event in 50,000.

## New assignments and distributions

We repeated all 340 conditions by seed. Counts of losses against that seed’s midpoint and average metrics follow **previous → revision**. The counts include conditions outside the fixed 17 and 23.

| Run | RMSE losses | Rate losses | Mean RMSE (pp) | Mean rate | RMSE wins vs midpoint in earlier 29 |
|---|---:|---:|---:|---:|---:|
| [Main](../../results/early/main.csv) | 17 → 0 | 23 → 7 | 0.101181 → 0.099866 | 2.8078% → 2.6945% | 29 |
| [Repeat](../../results/early/repeat.csv) | 16 → 0 | 19 → 10 | 0.101532 → 0.100210 | 2.8190% → 2.7062% | 29 |
| [Previous confirmation](../../results/early/confirm.csv) | 20 → 0 | **19 → 20** | 0.101906 → 0.100596 | 2.8793% → 2.7607% | 29 |
| [After freeze](../../results/early/check.csv) | 20 → 0 | 27 → 17 | 0.101409 → 0.100108 | 2.8507% → 2.7373% | 29 |
| [Equal trial counts](../../results/early/precision.csv) | 20 → 0 | 28 → 19 | 0.101288 → 0.099935 | 2.8369% → 2.7200% | 29 |

**RMSE gains persisted in all five runs, while rate losses varied by assignment.** The previous confirmation seed resolved 12 and added 13. The new post-freeze seed resolved 13 and added 3. Within the fixed 23 on that seed, rate losses fell from 12 to 6.

We **added the equal-count repeat after seeing seed differences**, holding the formula fixed. Seed 20261228 used 50,000 trials for each of 372 original and synthetic conditions. Of 19 rate losses in the synthetic 340, 17 persisted and 2 appeared. The increase over midpoint exceeded 1.96 MCSEs for reflected RF m4_a at 0.3 pp and P6 lower expansion and reflection at 0.2 pp. On the earlier 29, mean RMSE fell from 0.081813 to 0.081624 pp and mean rate from 1.1077% to 1.0897% against the previous method. Individually, 12 had higher RMSE and 5 had higher rates.

| Additional transformations | Conditions | RMSE losses | Rate losses | Mean RMSE (pp) | Mean rate |
|---|---:|---:|---:|---:|---:|
| [extra](../../results/early/extra.csv) | 224 | 29 → 5 | 18 → 12 | 0.091138 → 0.090141 | 2.5120% → 2.4602% |
| [fresh](../../results/early/fresh.csv) | 168 | 27 → 3 | **3 → 5** | 0.100808 → 0.099965 | 3.0344% → 3.0101% |
| [new](../../results/early/new.csv) | 160 | 15 → 3 | 10 → 6 | 0.092751 → 0.091621 | 2.4361% → 2.3668% |
| [holdout](../../results/early/holdout.csv) | 100 | 5 → 1 | 8 → 7 | 0.092788 → 0.092050 | 2.2621% → 2.2051% |
| [New stress test after freeze](../../results/early/stress.csv) | 156 | 20 → 8 | **8 → 10** | 0.105340 → 0.104514 | 3.1966% → 3.1596% |

The new stress test changed skew and SD jointly. [Three combinations exceeded the score range](../../results/early/audit.csv), leaving 39 combinations × four targets. All eight remaining RMSE losses came from P6 at asymmetry −0.2 with SD × 0.9 or 1.1. Each scale reused the same path across four targets. Three rate losses disappeared and five appeared. **Losses can persist and their counts can rise on new distributions.**

## Reproduction and limits

The existing 64 conditions informed design before the [rule freeze](https://github.com/Kowntaewook/sram-puf-cli/commit/5f49709fa9987216920abefb7e00b5e4703c1380). We checked the previous 1,768 conditions against their seeds, trial counts, stopping sizes and both metrics for midpoint and the previous method. The planned 32.52 million trials included 372 additional-seed and 156 new transformed conditions. The uniform repeat added 18.6 million, totaling 51.12 million trials over 2,668 condition–seed combinations. Adding 2 pp to all original scores preserved stopping size and adjustment.

`joint_gain_pp2` and `midpoint_gain_pp2` subtract revised MSE from each comparator’s MSE. `*_gain_pp` measures rate differences. Positive means improvement. `*_saved` and `*_created` count resolved and new exceedances on paired trials. `*_mcse_pp2` and `*_mcse_pp` divide the sample SD of paired differences by the square root of trial count. The 1.96 multiplier gauges resampling variability. Rare events, multiple comparisons and reused chips preclude treating this as independent significance testing.

These exploratory transformations and reassignments use existing chips. Other manufacturers and new chips require independent validation, especially the tendency for the first of nine positions after excluding the first XMC boot to have higher scores.

```sh
python3 src/early.py --view summary
python3 src/early.py --view rmse17
python3 src/early.py --view exceed23 --sample check
python3 src/early.py --view focus29 --sample precision
python3 src/early.py --view causes --target-rmse 0.4 --format csv
python3 src/early.py --view new-loss
python3 src/early.py --view losses --sample stress --format json
python3 src/early.py --scores examples/joint_scores.json --reference 9 --order 3 4 5 7 2 6 8 1 9
python3 src/early_study.py
python3 -m unittest discover -s tests
```

`losses` includes all losses against midpoint in the run, including originals. `new-loss` identifies losses absent from the previous method on that run. `changed` lists the 340 transformations. `resolved`, `retained`, `new` and `clear` indicate a removed, persistent or new loss, or neither method trailing midpoint. The last two commands rebuild all tables and run tests.

For live input repeat the balanced 12-board order and provide the actual position assigned to each design position. The example `--order` applies only to that file. Omit it for unknown schedules. Choosing the order after inspecting scores changes the tested design.
