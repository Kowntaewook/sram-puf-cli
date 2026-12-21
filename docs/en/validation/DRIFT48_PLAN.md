# Low-dispersion follow-up to the frozen M3 test

[Korean edition](../../ko/validation/DRIFT48_PLAN.md) · [Original](../../../validation/DRIFT48_PLAN.md) · [Results](../drift48.md)

Base 6f68780. M3 has informed this rule and is development data. Keep the 38 locked dependencies, existing CLI commands, observations, assignment design, stop checks, budget and the XMC route unchanged. Do not fit new coefficients. Only aggregate tables may be published.

## Decision fixed before scoring the new rule

On the external route take the equal-weight means of all 36 pair rates of each of the n preassigned boards (36, 30, 24, 24 for targets 0.2 through 0.5 pp). Let s be their sample SD in pp. Use their simple mean for point and center when s/√n ≤ 0.10 pp, half the tightest target. Also switch if omitting the single board farthest from that mean would give s′/√(n−1) ≤ 0.05 pp. This second check detects a tight group with one outlier. Retain every board when estimating. Otherwise use balanced unchanged.

The mean branch uses radius max(0.05, 2.58 s √(1/n−1/N)) pp with known frame size N, intersected with [0,100]%. The floor handles a constant sample. These are working intervals. Neither stopping nor selection confers nominal coverage. No panel label, whole-frame moments, truth, future slot or new measurement enters the rule.

## Tests

* Reproduce M3 on the existing streams and repeat on new assignment seeds 25005011 and 25005021 with the same block offsets. Use both windows separately. Each gets two streams of 50,000 per target. Keep the conditional design for the three rare 24 stops with 3,000 per stream. A bound excluding later stops means undefined coverage. Leave 36 and 48 out of success counts. Never add conditional to ordinary trials.
* Require empirical coverage ≥95% per supported pooled cell, report one-sided Wilson lower bounds adjusted over 8 natural or 24 planned stop cells per replay, and paired evidence for absolute bias and RMSE against balanced. Compare equally weighted cell averages of absolute signed bias, RMSE and full width. Compare the mean with the usual 95% t multiplier and no floor. Isolate old midpoint and old radius in two ablations. Preserve actual union, record and restart costs against fixed46, peak ≤48.
* Replay the balanced AuthentiMem gate on all 37 compositions, both windows, both ordinary streams and the five rare conditional designs. Check counts, seeds and proposal totals. Reuse historical scores only on exact branch identity. If any switch occurs, rescore affected cells. Separate the unchanged XMC records from replay.
* Stress the rule on the first window with 20,000 fresh assignments (seed 25006001, same orders across transformations). Shift M3 by −3 or +3 pp, expand deviations by 1.5, raise the first board by 2 pp, and test constant 3.7 and equal groups at 3.5 and 3.9. Compress the first AuthentiMem window around its mean to board SD 0.15 pp. Probe limits separately with compressed SD 0.50 pp and a single +10 pp board on the flat frame. These are numerical stress tests. Report failures. They add no independent devices.
* Check scalar and batch agreement, assignment validation and CLI with no optional dependencies. No claim about fresh hardware, general coverage or financial savings at equal accuracy.

## Exploratory follow-up after seeing the two boundary failures

The first gate undercovered at SD 0.50 pp on the transformed frame. When all sampled boards were identical it could miss the contribution of a single unseen board. Preserve those results in stress.csv. Adjusted coverage comparisons allow 1e-12 pp for endpoint ties throughout, including a zero-width t interval.

* Keep the two existing checks. Also take the mean if the sample SD after removing the farthest board, divided by √11, is at most 0.2 pp. This expresses the tightest precision target on one 12-board assignment block with one slot removed. Check old routing using each stratum's recorded minimum core SE converted back to SD. The minimum core SD on the recorded streams is already known to be about 0.683 pp. This follow-up uses that information.
* For a numerically constant reservation only, include the full range of possible means with one different board among N. A nine-reading board score lies between 0 and 100×20/36 percent. Keep the regular interval too. No changes to the point, observations, or treatment of nonconstant reservations.
* Replay the first stress cases with seed 25007001, plus the second AuthentiMem window compressed to SD 0.50 pp, a +8 pp singleton, and a synthetic panel preserving the first M3 board means. In the last case add 7.2 pp to pairs involving position one and subtract 1.6 pp from every pair. Check all reached stopping sizes. For each 0.50 pp panel supplement the rare target 0.2 pp, stop 36 with up to 3,000 exact ordinary rejection draws from independent blocks of 20,000 (seeds 25008000 and 25009000 plus block index, maximum 500 blocks). Keep conditional and ordinary scores separate. Do not count a sparse stratum with fewer than 3,000 trials as confirmed. Report all failures.
* Verify M3 equivalence by bounds and compare the first rule, extended rule and balanced with common assignments. This is exploratory on previously seen devices. Do not claim validation outside these cases.
