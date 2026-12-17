# Coverage across XMC campaigns and displaced UNO records

[Experiment reports](README.md) · [Korean edition](../ko/transfer48.md) · [Previous audit](precision48.md) · [All tables](../../results/transfer48/)

**Choose a design from the acquisition protocol before observing outcomes.** Use `shared` for the original spaced XMC records and `nearby` for nine consecutive starts. On the ten-board UNO sweep, `screen` uses measured temperature labels. If the labels are unreliable at planning time, `blind` is a separate 47-record option. Combining their requests would exceed the tested budget.

These are internal simulations. Both XMC years and the UNO grids informed development. Each target is the full-frame average of all 36 pair percentages per board. We retain the original point estimate and stopping rule. RMSE refers to the audit center. Each check requires the 95% Wilson interval for coverage to fall wholly in 94.5–95.5%, allowing point estimates slightly below 95%. Invalid intervals count as misses. The claims are per condition. The targets share allocations and the years share some boards.

## The XMC failures had different causes

- **XMC2016, 0.5 pp at 48 boards.** Continuing past both checks selects unusually dispersed samples. In the [paired comparison](../../results/transfer48/xmc.csv), the old staged center was 0.148 pp too high on average. Entire intervals fell above the reference in 4.28% of trials and below in 1.19%. Increasing bit counts alone reduced coverage from 94.523% to 92.584%. Lowering the center by 0.190 pp restored 94.768%. Adjusting the half-width gave **95.091%** (Wilson 94.995–95.185%) and reduced width from 2.694 to 1.035 pp.
- **XMC2015, 0.2 pp at 24 boards.** The previous bias was just +0.00026 pp. Coverage was 96.746% and the interval was too wide for the observed error. After changing the draw count and center, coverage still reached 96.629%. Reducing that half-width by 7.3% produced 95.127%. Late stops behaved differently. At 0.5 pp and 48 boards the old center was too high.
- **Why transfer is difficult.** In 2015 the population SD of the board means was 1.219 pp and the median 4.049%. In 2016 these were 1.439 pp and 3.761%. The earlier scale anchor, median divided by three, moved opposite to the spread. Fixing only the direction of bias cannot repair both types of miss.

## Same records, revised intervals

The [frozen comparison](validation/TRANSFER48_PLAN.md) uses seeds 20280911 and 20280921, one million allocations per year per seed. Within each assignment the bit comparisons are nested. Starting from the [previous formula](precision48.md), change the sample size (`draws`), add the shift (`shift`), then multiply the half-width (`shared`). With target $t$ in pp, $r=10(t-0.35)$, $h=\sqrt{1/n-1/N}$ and reserved prefix $n$, use these [empirical coefficients](../../src/transfer48_method.py).

| Stop | Comparisons per board | Shift in pp | Half-width multiplier |
|---|---:|---|---|
| 24 | 640 | $h(0.35-t/2)$ | $0.967-(n-24)/300$ |
| 36 | 256 | $-0.05-0.03r-0.02\operatorname{sign}(r)$ | $0.960+0.005r+0.006r^2$ |
| 48 | 640 | $-0.1-0.06r$ | $0.98+0.012r+0.007r^2$ |

The calculator uses no year identifier, reference mean or panel-specific quantile table. The coefficients were chosen after inspecting past outcomes and pilot simulations. Passing both years measures internal repeatability. It cannot establish transfer to unseen hardware.

| Frame | Rule | Overall | Early | By stop | Mean width (pp) | Mean RMSE (pp) |
|---|---|---:|---:|---:|---:|---:|
| XMC2016 | staged | 4/4 | 4/4 | 11/12 | 1.674 | 0.468 |
| XMC2016 | stable512 | 4/4 | 4/4 | 6/12 | 0.909 | 0.232 |
| XMC2016 | shared | 4/4 | 4/4 | **12/12** | **0.869** | **0.223** |
| XMC2015 | staged | 1/4 | 0/4 | 5/12 | 1.495 | 0.420 |
| XMC2015 | stable512 | 3/4 | 2/4 | 1/12 | 0.927 | 0.236 |
| XMC2015 | shared | 4/4 | 4/4 | **12/12** | **0.885** | **0.229** |

Means weight the four overall targets equally. Early combines 24 and 36. The narrower rule increased absolute mean signed bias on XMC2016 from 0.017 to 0.038 pp despite reducing RMSE. The 36-board intervals can also be wider than stable512. Every overall target improved in width versus staged.

**Rare check.** On XMC2015 the ordinary 0.5 pp, 48-board subset had 7,886 trials and shared coverage of 94.699% (Wilson 94.183–95.173%). This fails. With this subset alone, shared passes 11/12. The table follows the predeclared [separate replay](../../results/transfer48/rare.csv) for that cell. Seeds 20280931 and 20280941 produced 95,728 eligible paths from 24 million proposals. Coverage rose from 93.347% for staged to 94.944% for shared (Wilson 94.803–95.081%). These paths never enter the overall or early rates.

**Costs.** The prefix remains 24, 24, 30 or 36 boards at 0.5, 0.4, 0.3 or 0.2 pp. Reserve nine records on each even when the original procedure stops earlier. The [XMC2016 invoices](../../results/transfer48/cost.csv) charge the same union of requests for staged and shared, capped at 48 boards. Each seed prices the first 1,250 assignments in each of four batches. Compared with fixed46, the mean additional charge fell from ₩503,248 to ₩64,246 (87.23%) and total charge fell 22.70%. Differences from past savings estimates reflect new assignments. Computation, storage and prices for XMC2015 are outside this comparison.

## Consecutive starts need a different scale

The [first window test](../../results/transfer48/windows.csv) used records 29–37, 65–73 and 92–100. None overlap the original positions. On XMC2016 the mean within-board SD across pairs dropped from 1.075 pp to 0.412–0.515 pp. On XMC2015 it dropped from 0.788 to 0.415–0.471 pp. The original shared width was insufficient in every overall cell. Each window defines a different reference.

The [follow-up](validation/TRANSFER48_FOLLOWUP.md) used these results to develop `nearby`, a 160-draw variant with a separate spread adjustment. [Fresh allocations](../../results/transfer48/nearby.csv) use seeds 20281011 and 20281021, 400,000 per seed and window. The rule passed all 24 overall and 24 early checks. It passed 55/72 exact checks. Some rare subsets had fewer than 1,300 trials. Others had enough data and still missed.

| Frame | Rule | Overall | Early | By stop | Mean width (pp) |
|---|---|---:|---:|---:|---:|
| XMC2016 | staged | 0/12 | 0/12 | 17/36 | 1.329 |
| XMC2016 | shared | 0/12 | 0/12 | 4/36 | 0.794 |
| XMC2016 | nearby | 12/12 | 12/12 | 30/36 | 1.255 |
| XMC2015 | staged | 5/12 | 5/12 | 18/36 | 1.353 |
| XMC2015 | shared | 0/12 | 0/12 | 3/36 | 0.842 |
| XMC2015 | nearby | 12/12 | 12/12 | 25/36 | 1.300 |

## Three different UNO changes

The original [69.2335% result](../../results/transfer48/exposure.csv) swapped both labels and observations. A positional implementation lost the unusual record from its fixed anchors. Among 600,000 replays, 364,177 missed that record entirely, producing −0.853 pp bias. Drawing it twice produced +2.130 pp bias and 10.20% coverage. Two large scores can agree, reducing the estimated variance. Overall bias near zero masked those opposite errors.

1. **Swap2and7** permutes labels and records together. Sorting observations by actual temperature restores the original order exactly.
2. **OneBoard7** permutes only one board's observations with labels fixed. The diagnostic board is hidden from the policy. Read the two coldest records on every board and the third on the three boards with largest initial differences. Complete the nine records on the board maximizing $\max(D_{12},D_{13}/2,D_{23})$ among these three. This selected the same board in all eight single-board swaps. Its complete mean is permutation invariant. The eight results are therefore linked.
3. **StaleLabels** swaps observations on all boards while metadata stay wrong. Sorting and screening both fail here. The follow-up uses a random permutation of boards and positions in a balanced [47-record schedule](../../src/transfer48_followup.py). Each pair occurs on two or three boards. The method assumes at most one unusual record, flags scores above 30% and allows for a possible unobserved shift of 0–0.84 pp. These are empirical assumptions.

| Case | Rule | Coverage | Width (pp) | RMSE (pp) | Mean records |
|---|---|---:|---:|---:|---:|
| Swap2and7 | distinct | 69.395% | 5.039 | 1.292 | 47.499 |
| Swap2and7 | sorted | 95.306% | 2.068 | 0.420 | 47.499 |
| Swap2and7 | screen | 95.129% | 1.499 | 0.324 | 45.942 |
| OneBoard7 | distinct | 59.779% | 4.419 | 1.232 | 47.499 |
| OneBoard7 | screen | 95.129% | 1.499 | 0.324 | 45.942 |
| StaleLabels | screen | 76.277% | 5.297 | 1.528 | 45.942 |
| StaleLabels | blind | 95.168% | 1.669 | 0.437 | 47.000 |

[Screening comparison](../../results/transfer48/uno.csv) uses 500,000 plans per seed. [Label-free comparison](../../results/transfer48/blind.csv) uses the two follow-up seeds with 300,000 plans each. Screen passed the original, three additional grids, the joint permutation and eight individual moves. It used at most 49 records across ten boards. Blind passed 10/14, missing single-board moves to ranks 3, 4, 5 and 9. The counts exclude thermal transitions and computation. Ten boards cannot test 24-board stopping.

After screening, sample five of the remaining nine boards uniformly. On each, draw two distinct pairs among ranks 3–9. Calculate the previous six-score weighted mean. Apply the same weights to rank distances, subtract 10/3 from that weighted gap and multiply by 0.8. Subtract the result from the score. This control has expectation zero. Combine the completed board and nine times the sampled mean, divided by ten. For between-board sample variance $S^2$ of the five two-draw means and average within-board sample variance $V$, set $A=(1-5/9)S^2/5$ and $B=(1-2/21)V/18$. Multiply $0.9\sqrt{A+B}$ by the two-sided t critical value with upward-rounded degrees of freedom $(A+B)^2/(A^2/4+B^2/5)$. This is an empirical approximation.

## CLI and reproduction

```sh
python3 src/transfer48.py
python3 src/transfer48.py --view xmc --chip XMC2016 --stop 48 --target-rmse 0.5
python3 src/transfer48.py --view rare
python3 src/transfer48.py --view cost --method shared
python3 src/transfer48.py --view nearby --stop early --method nearby
python3 src/transfer48.py --view exposure
python3 src/transfer48.py --view uno --chip OneBoard7
python3 src/transfer48.py --view blind --chip StaleLabels
python3 src/transfer48.py --method shared --total 143 --target-rmse 0.5 --stop 48 --seed 42 --schedule --addresses 1308000 --format csv
python3 src/transfer48.py --method shared --total 143 --target-rmse 0.5 --stop 48 --input examples/transfer48_prefix.json
echo '{"levels":[-22.5,46.5,-1,11.5,24,34,-11,56.5,69]}' | python3 src/transfer48.py --method screen --seed 42 --input -
python3 src/transfer48.py --method screen --seed 42 --input examples/transfer48_screen.json
python3 src/transfer48.py --method blind --seed 42 --schedule
python3 src/transfer48.py --method blind --seed 42 --input examples/transfer48_blind.json
```

Use the same seed and order throughout. For shared and nearby, set the actual stop, population size and target. Supply one [full 36-pair mean and sampled count](../../examples/transfer48_prefix.json) per reserved board. For [screen](../../examples/transfer48_screen.json), start with nine temperatures. Add ten AB values, then three AC/BC rows in returned order. Finish with 36 full percentages for the chosen board and ten six-score rows for the other requests. For [blind](../../examples/transfer48_blind.json), supply ten arrays of pair percentages. In both plans, enumerate pairs in the **returned position order**, including repeats across requests. All examples are synthetic. Blind uses the seed to simulate 256 independent comparisons per clean pair group from its observed mismatch probability.

Run from the project root using the [project environment](../../README.md). Commands replace their own CSV tables. Keep the checksum-verified archive outside the repository.

```sh
python3.12 -B src/transfer48_study.py main
python3.12 -B src/transfer48_study.py rare
python3.12 -B src/transfer48_study.py windows
python3.12 -B src/transfer48_replay.py
curl -fL https://raw.githubusercontent.com/SEAL-IIT-KGP/The-SRAM-PUF-Calibration-Chronicles/b67b770c1f883f8cc6dce41206c859db0cc15307/Raw_data_UNO.zip -o ../uno.zip
python3.12 -B src/transfer48_uno.py ../uno.zip
python3.12 -B src/transfer48_replay.py --archive ../uno.zip
python3.12 -B -m unittest discover -s tests -p test_transfer48.py
```
