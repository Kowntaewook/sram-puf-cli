# What happened to the 62 conditions that trailed midpoint?

[Experiment reports](README.md) · [Korean edition](../ko/rounds.md)

**The revised estimator beat midpoint on RMSE in 55 of the original 62 conditions.** Seven losses remained and 22 new ones appeared among the other 278. Across all synthetic distributions, the loss count against midpoint fell from 62 to 29. The same seven original losses persisted under a different seed.

## Paired comparisons

Counts compare condition-level RMSE. Differences within 10⁻¹² percentage points (pp) count as ties. The lower-SD and two upper-tail rows are subsets of the 340 conditions.

| Revision vs midpoint | Wins | Ties | Losses |
|---|---:|---:|---:|
| 32 original conditions | 28 | 4 | 0 |
| 340 existing synthetic conditions | 240 | 71 | 29 |
| Subset with SD × 0.5 or 0.75 | 35 | 24 | 5 |
| Subset with upper tail expanded across all scores | 23 | 4 | 1 |
| Subset with upper tail expanded for chip means only | 24 | 4 | 0 |
| Same 340 with a different seed | 243 | 68 | 29 |
| 224 added after freezing the first candidate | 159 | 56 | 9 |
| 168 added after freezing the revision | 133 | 24 | 11 |

Against the preceding tail adjustment, the revision recorded 24 wins and 8 ties on the original data, and 231 wins, 83 ties and 26 losses on the 340 synthetic conditions. Among the original 62 losses, 58 improved and 4 worsened relative to that adjustment.

We also measured loss magnitude. Summing `max(0, candidate MSE − midpoint MSE)` with equal weight across all 340 conditions gave 0.114398 pp² for the tail adjustment and 0.008841 pp² for the revision. **Total excess MSE fell 92.3%.** This metric counts only losses to midpoint. The largest RMSE deficit fell from 0.046660 to 0.015969 pp.

### Examples at target 0.4 pp

Each row gives RMSE in pp from 50,000 trials against the nine-position reference.

| Condition | Midpoint | Prior tail rule | First candidate | Revision |
|---|---:|---:|---:|---:|
| XMC2016, original | 0.231788 | 0.211051 | 0.179386 | 0.180252 |
| XMC2016, SD × 0.75 | 0.136237 | 0.162169 | 0.133956 | 0.133756 |
| XMC2016, expanded upper tail | 0.219906 | 0.248541 | 0.210437 | 0.210185 |
| STM32, SD × 0.5 | 0.153839 | 0.160163 | 0.151161 | 0.150318 |
| STM32, expanded upper tail | 0.295041 | 0.294683 | 0.294174 | 0.287643 |
| RF m2_b, reflected | 0.077450 | 0.084393 | 0.075744 | 0.075744 |

For XMC2016 at SD × 0.75 and with the upper tail expanded, MSE reductions against midpoint were 0.000670 and 0.004181 pp², with paired Monte Carlo standard errors of 0.000210 and 0.000548 pp². However, the **shares of absolute errors above target** were 0.840% and 7.020% for midpoint and 0.978% and 9.918% for the revision. Midpoint performed better on both conditions when avoiding target exceedance took priority.

[Summary](../../results/round/summary.csv) · [Original and synthetic data](../../results/round/main.csv) · [Second seed](../../results/round/repeat.csv) · [First candidate](../../results/round/first_summary.csv)

## Why the 62 losses occurred

Among the [previous experiment’s](robust.md) 340 synthetic conditions, we fixed the 62 where the tail adjustment had higher RMSE than [midpoint](guard.md). All used the nine-position reference, with 30 scale and 32 shape changes. XMC2016 contributed 15, STM32 14, P6 4 and RF 29.

For each paired trial we computed **tail squared error − midpoint squared error**. We grouped trials by the four possible combinations of apply and skip, summed each group’s differences and divided by all trials in that condition. The four contributions sum to the condition’s MSE difference. We classified the largest positive contribution as the main source of loss. This decomposition explains decision differences without identifying physical mechanisms inside the chips.

| Largest contributor | Conditions | Observation |
|---|---:|---|
| Only the tail rule corrected | 43 | A large lower deviation alone sometimes led to excessive upward adjustments on STM32 and RF. |
| Only midpoint corrected | 18 | Skipping beneficial corrections caused large losses on XMC2016. |
| Both corrected | 1 | Adjustment sizes differed. |

**Frequency and magnitude differed.** With equal weights on the 62 conditions, the eight XMC2016 cases involving SD × 0.75 or upper-tail expansion accounted for 75.3% of excess MSE. The following counts use 50,000 trials at target 0.4 pp.

- At XMC2016 SD × 0.75, midpoint alone corrected 10,959 times. The tail rule skipped 10,531 of those because both deviations were small. Midpoint reduced absolute error in 9,878.
- With the XMC2016 upper tail expanded, midpoint alone corrected 9,965 times. The tail rule skipped 9,789 for the same reason and midpoint helped in 9,946. Even with a longer population tail, a sample that stops early may miss large observations.
- At STM32 SD × 0.5, all 2,122 adjustments unique to the tail rule came from the lower tail. Of those, 1,478 increased error. Reflected RF m2_b showed 2,834 harms in 4,282 applications.

[Condition-level MSE decomposition and correction counts](../../results/round/causes.csv)

## Changes to the estimator

The [first candidate](../../src/round_adjustment.py) and [revision](../../src/balanced_adjustment.py) retain the 24-, 36- and 48-board checkpoints. Decisions use the observed prefix and reference choice. Numerical baselines come from XMC2015. Preliminary results on existing evaluation data informed the choice of statistics and multipliers.

1. **Concentration by position.** Each position appears in four triples of the [12-board balanced design](../../src/boot.py). Compare every score in the one-third including a position with every score in the remaining two-thirds. Average 1 for a higher included score, 0.5 for a tie and 0 otherwise. Use the highest average across nine positions. If several tie for first, select no single group.
2. **Clear upper tail.** Trim one-sixth from each end and use the remaining mean. The excess above the upper-sixth cutoff in XMC2015, summed and divided by all scores, is 0.31039 pp. Add this amount scaled by 0.6–1.25 according to the sample IQR and the distance from median to maximum.
3. **Few high observations.** Check position concentration and within-group dispersion together. Look for a narrow center and maximum rank contrast of at least 0.8. Check lower deviation and evidence from the opposite end. A contrast of at least 0.95 with sufficient total range also warrants consideration. Downweight the trimmed candidate as the mean of the smallest two-thirds of absolute deviations from group medians rises. Keep the raw mean if the candidate lies outside the observed range.
4. **Default estimate.** With weak evidence, retain the mean or move a short distance toward the median. A broad center and high position concentration can trigger a count-weighted average of the two group medians. Only part of this default calculation differs between candidates. Both retain the previous tail adjustment for the 101-boot reference.

### Revision after upper-tail tests

With a wide range, the first candidate sometimes assigned 10% weight to the midrange. It trailed midpoint in all 12 STM32 conditions with upper-tail coefficient 0.375. At SD × 0.875 and target 0.2 pp, even the default calculation without the two tail proposals gave an RMSE of 0.172132 pp.

For nine positions, the revision revisits samples with no accepted tail proposal and a total range at least six times the XMC2015 IQR. Outside the two-group median case, let M be the sample median and C the midrange. Let L and R be distances from the median to the minimum and maximum.

- If the middle 50% span at least half the total range, give C a weight of 10%.
- Otherwise use `β = 0.5 × clip(3L/R − 1, 0, 1)` and `0.9 × sample mean + 0.1 × ((1 − β)M + βC)`. Set β = 0.5 when R = 0. This limits the influence of C when only the upper end is unusually distant.

[First plan](validation/ROUND_PLAN.md) · [Revised plan](validation/BALANCED_PLAN.md) · [Hashes of first results](../../validation/round_first.sha256)

### Remaining losses and costs of the revision

The seven persistent losses were XMC2016 at SD × 0.75 with targets 0.2 and 0.3 pp, XMC2016 upper-tail expansion at 0.5 pp and P6 at twice the SD for all four targets. The largest gap remained at XMC2016 SD × 0.75 and target 0.2 pp, with midpoint at 0.116076 pp and the revision at 0.132045 pp. The four P6 conditions also trailed the preceding tail rule.

All **22 new losses** among the other 278 came from P6 and RF. The maximum gap was below 0.000454 pp. A second seed also yielded 22 new losses with a different membership. Use `--view new-loss` to inspect these rows.

The revision improved on the first candidate in all 12 strongly expanded STM32 conditions. Eight recovered against midpoint. Midpoint retained its lead at all four targets combining SD × 0.6 and coefficient 0.375. For SD × 0.875, coefficient 0.375 and target 0.2 pp, RMSE was 0.153142 pp for midpoint, 0.171993 pp for the first candidate and 0.151157 pp for the revision.

Against the first candidate, the revision had 43 wins, 200 ties and 97 losses on the original 340. Across the additional 224, losses to midpoint fell from 17 to 9. In the 168 conditions tested after freezing the revision it had 52 wins, 108 ties and 8 losses against the first candidate. We made the revision the CLI default to prioritize large losses under upper-tail expansion. Among the 62 original losses, adding the two tail proposals to the first candidate’s default calculation gave 19 wins, 6 ties and 37 losses. Changes to the default calculation also contributed to the overall recovery.

### Transformation strengths and seeds

- The original 32 used 50,000 trials each with seed 20261216. The existing 340 used 20261217 with 50,000 trials at 0.4 pp and 10,000 at other targets. Seed 20261219 used 50,000 trials each for the 62 losses and 10,000 elsewhere. Across 1.92 million original-data trials from both seeds, adding 2 pp to every score preserved stopping sizes and correction decisions.
- The [additional 224](../../results/round/extra.csv) used nine-position panels with SD factors 0.6 and 0.875 and upper-tail coefficients 0.125 and 0.375 separately and together. These informed the revision. The [new 168](../../results/round/fresh.csv) crossed coefficients 0.2 and 0.325 with SD factors 1, 0.7 and 0.95. The two sets used seeds 20261220 and 20261221, respectively, and 10,000 trials each.
- For deviation z from the original mean, upper expansion computes `z + coefficient × |z|`, then restores the mean and SD. Scaling multiplies only deviations from the original mean. We recomputed the full combination mean for scoring and recalculated stopping for each transformation on nine-position data.
- The final comparison covers 18.52 million trials in 1,136 conditions, counting overlapping reruns of the first candidate once. Each condition corresponds to a target of 0.2, 0.3, 0.4 or 0.5 pp.

## Reproduction and scope

```sh
python3.12 -B -S src/rounds.py --scores examples/xmc2016_scores.json --reference 9 --format json
python3.12 -B -S src/rounds.py --view causes
python3.12 -B -S src/rounds.py --view prior62 --repeat
python3.12 -B -S src/rounds.py --view new-loss --format csv
python3.12 -B -S src/rounds.py --view fresh --target-rmse 0.4
python3.12 -B -S src/round_study.py
python3.12 -B -S -m unittest discover -s tests -p test_rounds.py
```

Supply 24, 36 or 48 scores in a JSON array. Each score is the mismatch rate computed from three records per board. Enter `4` for 4%. **Repeat the balanced schedule in the same order every 12 boards.** The nine position labels can be permuted once. Scores alone cannot verify the assignment. Omit the score file to view stored results.

The [study code](../../src/round_study.py) checks hashes of score aggregates and previous adjustments, reproduces midpoint and tail RMSE and stopping counts, rebuilds the first candidate’s tables in memory and verifies seven hashes. It also stores [loss attribution](../../results/round/causes.csv) and [ranges, skewness and kurtosis](../../results/round/audit.csv).

- `raw`, `midpoint` and `robust` refer to the raw mean, midpoint and prior tail rule. `base` removes the two tail proposals from the first candidate for nine-position component comparisons. `round` is the first candidate and `balanced` the revision.
- `*_minus_balanced_mse_pp2` averages paired comparator squared error minus revision squared error. Positive favors the revision. `*_mcse_pp2` measures Monte Carlo uncertainty from resampling fixed chips. `*_exceed_pct` is the share with absolute error above target.
- `applied` counts nonzero amounts subtracted from the mean. `helped` and `harmed` count absolute error decreases and increases against the raw mean. Rounding may produce ties. The default calculation can adjust the estimate even with `tail_weight` zero. Check `applied` and `shift_pp`.
- This exploratory design reused aggregate scores and synthetic transformations. The estimator receives no panel name or full reference, but earlier data influenced its design. Physical feasibility and performance on new chips remain unverified. Four RF configurations share chips and targets reuse samples, so conditions are dependent.
