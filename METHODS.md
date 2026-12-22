# Sampling error for SRAM measurements

[한국어](METHODS.ko.md) · [Project guide](README.md) · [Post-stopping intervals](docs/en/portable48.md) · [Precision and thermal design](docs/en/precision48.md) · [Transfer tests](docs/en/transfer48.md) · [Consecutive starts and unlabeled UNO records](docs/en/balance48.md) · [Consecutive-start bias](docs/en/center48.md) · [Adjustment by stop](docs/en/tail48.md) · [Bias and RMSE](docs/en/moment48.md) · [Holdout checks](docs/en/stable48.md) · [Narrower intervals](docs/en/narrow48.md) · [Unseen windows](docs/en/bridge48.md) · [Year bias and width](docs/en/scale48.md) · [Adaptive intervals](docs/en/local48.md) · [Error prediction](docs/en/trim48.md) · [Bias weighting](docs/en/guard48.md) · [Cross-year transfer](docs/en/fold48.md) · [Paired errors](docs/en/paired48.md) · [Missing training windows](docs/en/resilient48.md) · [Automatic center selection](docs/en/switch48.md) · [Selection accuracy](docs/en/rank48.md) · [Independent SRAM validation](docs/en/residual48.md) · [Coverage by stop](docs/en/strata48.md) · [Variance and manufacturer-free estimates](docs/en/variance48.md) · [Chip composition](docs/en/shift48.md) · [Bias at rare stops](docs/en/response48.md) · [Correction strength](docs/en/joint48.md) · [Narrower intervals and external estimation errors](docs/en/taper48.md)

## What the estimate measures

For each board $i$, let $D(i,u,v)$ denote the percentage of bit addresses that differ between records $u$ and $v$. For a subset $s$ of $k$ positions, $X(i,s)$ averages all $\binom{k}{2}$ pair scores within the subset. Each sampled board contributes one such score. The target $\mu$ averages all 36 pairs on all $N$ boards in a specified nine-position frame. A pair can share measurements with other pairs on the same board. The sampling unit for this calculation is the board.

The original STM32 study uses 84 boards and nine recording dates. A read covers 80 KiB, concatenated from 160 regions in address order. All reads have equal weight in this section. The cost model prices the actual acquisition schedule separately. Replacing mismatch by agreement changes the estimand to $100-\mu$ and preserves absolute errors and RMSE.

## Three fixed designs

Draw $n$ distinct boards uniformly without replacement. In the **shared** design, draw one uniform $k$-subset for every board to use. In the **independent** design, draw a separate uniform subset for each board. In the **balanced** design, randomly permute the nine position labels once and randomly assign boards to the rows of a pair-balanced block schedule. Every pair occurs equally often. This can require more active measurement days than a shared design.

Each board has marginal pair inclusion probability $k(k-1)/(9\times8)$. All three means are unbiased under this fixed design. At $k=9$ the designs coincide. The result does not automatically extend to early stopping.

## Exact mean squared error

For fixed $k$, decompose the complete board-by-subset matrix into its grand mean, board effect, subset effect and residual.

```text
X(i,s) = μ + A(i) + C(s) + E(i,s)
A(i)   = mean over subsets of X(i,s) − μ
C(s)   = mean over boards of X(i,s) − μ
f      = (N − n) / [n(N − 1)]
g      = N / [n(N − 1)]
```

Let $V_b$, $V_t$ and $V_e$ be the population means of the squares of $A$, $C$ and $E$. Sum each row below for MSE in squared percentage points. Take its square root for RMSE.

| Design | Boards | Subsets | Interaction |
|---|---:|---:|---:|
| Shared | $f V_b$ | $V_t$ | $f V_e$ |
| Independent | $f V_b$ | $V_t/n$ | $V_e/n$ |
| Balanced | $f V_b$ | 0 | $g V_e$ |

The shared schedule samples one column first. Independent schedules draw columns independently conditional on the chosen boards. A balanced schedule cancels the common subset effect and makes the sum of scheduled residuals zero for each board. For any two different assigned rows, sampling boards without replacement multiplies the corresponding population covariance by $-1/(N-1)$. The sum of off-diagonal covariances across scheduled residual columns equals the negative of the sum of diagonal variances. Substitution into the variance of the mean, followed by averaging over label permutations, gives $gV_e$.

In the sensitivity analysis with replacement, both $f$ and $g$ equal $1/n$. This resamples observed profiles and supplies no independent manufacturing lots.

## Reconstructing the 144-read schedules

[Date order](data/audit.json) and [block rows](results/schedules.csv) use nine positions. Each occurs 16 times. For $k=2,3,4,6,8,9$, pair frequencies are 2, 4, 6, 10, 14 and 16 respectively.

- Use each pair twice for $k=2$, each leave-one-out set twice for $k=8$, and the complete set 16 times for $k=9$.
- Repeat the 12 lines of the affine plane of order three four times for $k=3$. Repeat their complements twice for $k=6$.
- For $k=4$, cyclically shift the zero-based blocks (0,1,2,3), (0,1,3,6), (0,1,4,5) and (0,2,4,6) modulo nine.

The primary estimates are analytic. A 50,000-draw Monte Carlo check per design uses NumPy's default generator and seed 20261216 + 10k + design index (0, 1, 2 in table order). The simulated 95th percentile of absolute error describes design error. Leave-one-board-out checks recompute the reference on the other 83 boards. Leave-one-date-out checks admit only feasible designs on eight dates, excluding nine-date blocks. Alternative budgets use exact equal allocations and shared or independent schedules. The feasible set varies with budget.

## Holding daily workload fixed

An additional 72-board, two-read control keeps 16 reads on each of nine dates. Arrange dates in a random cycle and use its nine edges as the pairs for nine boards. Repeat independently eight times. This controls workload while allowing pair frequencies to vary. It samples a particular family of schedules.

Enumerate all $9! / 18 = 20{,}160$ undirected cycles. For each cycle define a vector $w$ with weight 1/9 on selected pairs and zero elsewhere. Write $u$ for the vector of 36 common pair effects, $H$ for the across-board mean of the cycle variance of $w^T E_i$, and $E_i$ for each board's residual vector. The resulting variance is

$$fV_b + \operatorname{Var}_w(w^T u)/8 + gV_e - H/(N-1).$$

[The enumeration](src/matched.py) also runs a 50,000-draw check. For any fixed $n,k$, the advantage of balancing over shared scheduling in MSE is $V_t-V_e/(N-1)$. The corresponding advantage over independent scheduling divides this difference by $n$. Either difference can be negative.

For the cycle comparison, let $B$ be the 36-by-9 pair incidence matrix and $Q=I-B(B^T B)^{-1}B^T$. With $u$ treated as a row, define $C^*=\operatorname{mean}((uQ)^2)$ and $H^*=\operatorname{mean}((EQ)^2)$ using elementwise squares. The cycle MSE minus balanced MSE is

$$[C^* - H^*/(N-1)]/72.$$

Each edge has selection probability 1/4. Two incident edges have joint probability 2/56, and disjoint edges have probability 4/56. Projected residuals $z$ sum to zero at each vertex. The ordered adjacent and disjoint cross-products sum to $-2\sum z^2$ and $\sum z^2$. Their weighted contributions cancel. The cycle average has variance $\operatorname{mean}(z^2)/9$. Eight independent cycles divide this by eight, with the finite-board covariance adjustment above.

[Diagnostics](src/diagnostics.py) agree with enumeration to within $10^{-12}$ squared percentage points on 29 panels. The residual share of common pair variation was 28.09% on STM32, 1.36% on XMC2015 and 2.39% on XMC2016. These are retrospective diagnostics.

## XMC data processing and scope

[TUM's archive](https://www.ce.cit.tum.de/en/eisec/mitarbeiter/florian-wilde/publication-downloads/) contains the [2015](https://gitlab.lrz.de/tueisec/PQAS/-/tree/master/matlab/datasets/SRAMxmc/data) and [2016](https://gitlab.lrz.de/tueisec/PQAS/-/tree/master/matlab/datasets/SRAMxmc16/data) campaigns. See [Wilde 2017](https://doi.org/10.1145/3031836.3031839) and [the dissertation, §1.9.4](https://mediatum.ub.tum.de/doc/1612868/#page=56). File counts give 144 and 143 boards, each with 101 ordered power cycles, or 28,987 reads. The campaigns share some boards. Independent row shuffles break cross-year identifier matching.

The original checks verified SHA-256 for six archive parts, hexadecimal board identifiers, exactly one record for each index 1–101, and 163,840 bytes per record. The 2016 sensor file is excluded. Following [the reference code](https://gitlab.lrz.de/tueisec/PQAS/-/blob/master/matlab/datasets/SRAMxmc/readXMCdata.m), filtering the second memory in bytes removes 212 leading and 128 trailing bytes, leaving 1,308,000 bits. The unfiltered 1,310,720-bit control gave the same top allocation in both years.

- The spread window uses cycles 1, 14, 26, 39, 51, 64, 76, 89 and 101. The no-first window replaces cycle 1 with cycle 2. XMC positions are reboot indices.
- Eleven disjoint nine-cycle blocks partition cycles 2–100. They reuse boards. Among the 22 balanced comparisons, 72 × 2 led in 15 and 48 × 3 in seven. At 72 × 2, balancing beat a shared schedule in 11.
- Each nine-position analysis uses its own complete reference. The full 5,050-pair averages are 4.0831% and 3.8842%, compared with 4.4055% and 4.2635% for the two spread windows. Nine-position RMSE excludes this window discrepancy.
- Repeated random subsets of 84 XMC boards gave 48 × 3 the best balanced result in 825 and 870 of 1,000 draws, with a new reference per draw and seed 20261216. This is a sensitivity check on existing observations.
- [Replication](src/replicate.py) checked 50 settings at 50,000 draws each. The largest relative discrepancy was 0.713%. Effects below 0.1% require the analytic comparison for interpretation.

## Width after early stopping

The [taper comparison](docs/en/taper48.md) holds the assigned chips and the 24, 36 and 48 chip stopping tests fixed. The reserved prefix has 24, 24, 30 or 36 chips at targets of 0.5, 0.4, 0.3 or 0.2 percentage points respectively. With prefix length $n$ and stop $k$, the union has $\max(n,k)$ chips and costs $9n+3\max(0,k-n)$ reads in the external study. XMC uses the previous invoice model.

For XMC the center is the previous 40% correction. The reported half-width is multiplied by 0.94 after computing the point. For AuthentiMem the center is joint plus 80% of a 70/30 blend of two regularized adjustments. Both use the same 90 observable terms per target and stop. The first penalizes variance growth at two stops. The [frozen table](results/taper48/parameters.csv) includes a separate half-width per target and stop. Each is the maximum of 16 empirical 97.5th percentiles of absolute error from separate draws, rounded up to 0.01 percentage points. Both the fit and the calibration reuse the same eight chip compositions.

The [paired check](src/taper48_pairs.py) uses the product of the mean sum and mean difference of signed errors to determine the sign of the difference in squared biases. The mean of the per-draw product estimates the MSE difference. An improvement in both requires both signs to be positive after accounting for Monte Carlo error. The comparison concerns this finite panel.

## Separate interval midpoint after stopping

[Margin comparison](docs/en/margin48.md) keeps the observation contract above. XMC scales both taper radii by 0.975. The [external estimator](src/margin48_external.py) adds a regularized linear adjustment in 40 observable terms to taper and clips the estimate to [0, 100]. The terms describe score bands, the difference between earlier estimators, within-sample spread and the gap between triple and prefix scores. The coefficients depend only on the target and the observed stop.

The [fit](src/margin48_pilot.py) penalizes bias, MSE, variance growth relative to joint at four stops and losses on earlier comparison sets. These penalties are soft. The two sensitive 48-chip cells blend the first and alternate fits in proportions 35% and 65%. All cells take 80% of the step before four fixed pilot intercept offsets. The [table](results/margin48/parameters.csv) already includes these factors.

With signed error $e$ and offset $s$ on the grid from −0.060 to 0.060 by 0.005 percentage points, minimize the largest development-frame empirical 97.5th percentile of $|e+s|$ plus $0.05|s|$. Round that largest percentile up to a multiple of 0.005 to obtain radius $h$. The interval is $[p+s-h,p+s+h]$. Bias and RMSE always use $p$. Report the one-sided Wilson lower limit with tail area $0.05/3120$ per pooled exact cell. This is a Monte Carlo check conditional on the recorded panels.

## Automatic use of the final external correction

In [select48](docs/en/select48.md), let $p$ be the taper point, $d$ the margin point minus $p$ and $e$ the signed taper error. Applying the correction changes squared error by $d(2e+d)$. During pilot fitting a logistic probability $q$ gives the expected signed error $e+qd$ and expected squared error $e^2+qd(2e+d)$. The loss combines the absolute mean error and root mean squared error by condition with penalties for degradation. A final binary decision uses the [frozen table](results/select48/parameters.csv).

At prediction time, the [decision](src/select48_external.py) uses a score $a+\mathrm{sign}(d)(b+w^T x)$, with 20 terms including $d$, the measured distribution and differences between earlier estimates. Apply for positive scores with nonzero change. Otherwise return $p$. Both branches use the same margin shift and radius around the chosen point. The outcome and the panel mean are used only in pilot fitting and evaluation. The [selector-only holdout](src/select48_folds.py) excludes one composition from fitting and threshold calibration, with both windows removed together.

## Composition holdouts and signed corrections

In [Composition holdouts and signed corrections](docs/en/shrink48.md), let $a$ be the [fixed point](src/shrink48_external.py) and let $X$ contain the three differences taper − joint, taper − stable and margin − taper. At each stop and target the point is $a+Xw$, clipped to [0, 100]. The interval uses the margin offset and half width. The live path uses reached observations only.

Let $e$ be the anchor error. Average within each composition, window and pilot batch first and give those frames equal weight. Define $G=E[X^T X]$, $H=E[\bar X^T\bar X]$ for frame means and $c=E[X^Te]$. The [fit](src/shrink48_pilot.py) solves $(4G+0.5\operatorname{diag}(G)+100H)w=-c$, retaining the diagonal as a matrix. The last term penalizes large average adjustments inside a single frame.

For each omission remove both windows from both pilots. Compare fixed and refitted predictions in the same held-out cell. For prediction change $d$, the sensitivity is $\sqrt{\operatorname{mean}_{cells}(\operatorname{Var}(d)+E[d]^2)}$. Absolute bias is the mean of cellwise absolute signed means. Mean RMSE averages cell roots. The [anchor and penalty strengths](validation/SHRINK48_POLICY.md) are conditional design choices retained across refits. The previous selector is recalibrated within each fold. Coverage uses a one-sided Wilson tail of 0.05 divided by 3,216 for primary cells and by 192 for refits.

## Sensitivity to the middle score band

[How much depends on middle20?](docs/en/pool48.md) uses the [same three disagreements](src/pool48_pilot.py) with a revised fixed term based on the observed score fractions below 1, from 1 to under 3, from 6 to under 9 and at least 9 percent, plus taper and the observed mean. Retain the reserved prefix score for each reserved board. Append only reached continuation scores. With $e$ now the adjusted fixed error, solve $(5G+0.5\operatorname{diag}(G)+150H)w=-c$ on the retained frames. Each omission removes both windows in both pilot batches. Earlier fitted models and the pilot-informed fixed terms stay unchanged.

The [follow-up](src/pool48_external.py) combines the resulting pool prediction and shrink at the same stop. The [frozen weights and linear terms](validation/POOL48_GUARD.md) apply to the corresponding refitted predictions too. The sensitivity statistic averages the absolute difference in **mean predictions per cell** between single and double exclusion on the same 168 cells. It does not measure the average movement of individual predictions. Exact cells are equally weighted. Natural results average errors over ordinary assignments within each composition, window and target before taking absolute bias and RMSE.

## Natural stopping and bias at 48 chips

[Natural stopping and bias at 48 chips](docs/en/natural48.md) combines signed errors and squared errors across ordinary assignments **before** taking the absolute mean and root mean square. A natural cell fixes composition, record window and target. Exact cells also fix the stop. The [replay](src/natural48_mixture.py) keeps conditional oversampling out of all natural calculations. The union size is $u=\max(n,k)$ for reserved size $n$ and stopping count $k$, with $9n+3(u-n)$ reads. The [new point](src/natural48_external.py) uses reached scores, the two previous predictions and the same offset and half-width.

For a natural cell, let $a,g$ be signed shrink and guard biases. Let $d$ be the frequency of stopping at 48 times the difference between their signed conditional biases (guard minus shrink). The [decomposition](src/natural48_report.py) allocates $sd$ to that stop and $|g|-|a|-sd$ to the earlier stops, using $s=(|g|-|a|)/(g-a)$ or the sign of $a$ when equal. This is an additive accounting convention when the bias changes sign. The counterfactual changing only the late estimate is also recorded as $|a+d|-|a|$.

For descriptive Monte Carlo standard errors, delete each of ten matched assignment batches across all windows, targets and compositions. With $D_i$ the paired mean change after deletion, the jackknife variance is $9\sum_i(D_i-\bar D)^2/10$. Small signed biases can make the absolute-value statistic sensitive to crossings. The calculation measures assignment variability conditional on these recorded panels.

## Matched refits after removing chip compositions

[Calibration study](docs/en/robust48.md) · [Solver](src/robust48_pilot.py) · [Training masks](src/robust48_augmented.py)

Let $p$ denote natural and $p_0$ the same calculation with the two final sets of three slopes zeroed. For common stops the estimate is $0.75p+0.25p_0+x^T w$, clipped to [0,100]. Use one 22-component vector for all stops at 48 and a second for the other common cells. Only the reached and reserved scores enter $x$. The five rare cases use the [listed offsets](validation/ROBUST48_AUGMENTED.md). The interval offset and radius remain unchanged.

For each development group and metric, form the change from natural minus a fixed preference in pp. Minimize the largest of these values plus $0.6 E[(x^T w)^2]+0.000003\|w\|^2$. The expectation averages within each stop size and then across the three sizes. In fitting, replace absolute bias $|b|$ by $\sqrt{b^2+10^{-8}}$. Evaluation uses $|b|$. The simulated training objective includes common stops weighted by their ordinary frequency. All stops contribute at their actual frequency in the ordinary evaluation.

The 56 matched cells have exactly the same compositions, windows and targets across fits. Within each cell, if $d$ is the paired change in prediction from the full fit, report $|E[d]|$ and $\sqrt{E[d^2]}$ separately. Average those values across the 56 cells. The first summarizes movement of means. The second includes movement of individual predictions. Exclusion fits retain the upstream models and the fixed design choices.

## Bounded corrections and interval width

See the [paired experiments](docs/en/range48.md), [fit](src/range48_pilot.py), [frozen weights](results/range48/parameters.csv) and [scalar calculator](src/range48_external.py). The stop, target and prefix follow robust48. Let $p$ be the robust estimate, $m$ the robust interval midpoint and $h$ its half-width. Use one 36-dimensional vector $x$ per common pair with an intercept, empirical frequencies, positive parts relative to $p-3.7$, mean, population standard deviation, excess above 9 and summary frequencies from the reserved boards. A prefix score averages all 36 pairs. Beyond that prefix only reached triple scores enter.

For the seven pairs in COMMON order, apply $d=\operatorname{clip}(x^T w,-0.04,0.04)$ and $q=\operatorname{clip}(p+d,0,100)$. The first estimate is $q$. The second is $p+f(q-p)$ where $f=1/3$ at 0.5 pp and 48 boards and $1/2$ otherwise. Both use $m\pm(h-r)$ with $r=(0.018,0.020,0.015,0.025,0.025,0.030,0.035)$ pp in order. Set $d=r=0$ for the five rare pairs. The stored midpoint may differ from the point estimate.

Pilot fits use 18,000 assignments per development composition and window, 12,000 per simulated removal and window. Normalize by the number reaching common stops at that target. With $e=p-\mu$, optimize the pre-clipping changes in smoothed absolute bias $\sqrt{10^{-9}+E[e]^2}$ and the tangent upper bound $E[2ed+d^2]/(2\sqrt{E[e^2]})$ on RMSE change. SLSQP minimizes the largest group mean change relative to its target, plus 0.14 times mean within-cell adjustment variance and 0.000008 times squared weight norm. The six groups cover development cases, earlier losses including stressed pilots, simulated profiles 1–6, remaining development or profile 0–6 cases, profiles from 7 onward, and profiles 7 and 12. The first three bias targets are −0.000135, −0.000315 and −0.0009 pp. Other targets are zero. These preferences do not constrain individual test outcomes.

Refit 252 weights per fold using the archived slope and shape fits for that omission. Keep the feature map and all tuning choices fixed. Report RMS movement on the same assignments relative to the method's own full fit, then average across matched cells. For paired errors $a,b$, compare the signs of $E[a-b]$ and $E[a+b]$ and measure $E[(a-b)(a+b)]$. Adjust normal intervals for three statistics per comparison across 2,368 full comparisons and separately across 1,920 or 2,880 omission comparisons. Coverage uses one-sided Wilson bounds across 3,552 full cells per candidate. The uncertainty describes finite simulation on fixed panels.

## Independent M3 replay

The [M3 report](docs/en/m3_48.md) compares the unchanged external models under a [fixed protocol](validation/M3_48_PLAN.md). One panel of 154 devices supplies two sets of nine consecutive readings. Draw 48 distinct device indices, apply the same permutation of the nine positions to each 12-slot block, then evaluate the existing sample SE rule. For each target the estimator sees the reserved full scores and only the triples reached at stopping. The two assignment streams and the stop-conditional draws stay separate. Data and hardware labels never enter fitting.

For a proposed stop at $k$, bound the sample standard error using the minimum and maximum triple score $l_i,u_i$ on each device. At any center $c$ form $a_i(c)=\max((l_i-c)^2,(u_i-c)^2)$. The sum of squared deviations about the sample mean is at most the sum about $c$. Since each device is used at most once, the sum of the largest $k$ values of $a_i$ bounds that sum. Divide by $k(k-1)$, take the square root and minimize over 101 equally spaced centers across the observed range. [The evaluator](src/m3_48_study.py) adds a small numerical margin. An upper bound below the target excludes later stops. Unreachable cells receive no estimate or pass flag.

Natural estimates use all ordinary assignments. Exact-stop results for the original five rare pairs use separate rejection draws when attainable. The other attained M3 pair uses ordinary draws. The 24-cell Wilson correction includes unreachable cells in the multiplicity count. An [exploratory diagnostic](src/m3_48_trace.py) reuses the natural draws to compare intermediate means after scoring. Its prefix mean has a simple check on this panel because stopping is deterministic. For population standard deviation $s_N$ with divisor $N$, the sampling RMSE for $n$ reserved devices is $s_N\sqrt{(N-n)/(n(N-1))}$.

## Low-dispersion switch

The [protocol](validation/DRIFT48_PLAN.md) separates the first switch from the follow-up in [drift48](docs/en/drift48.md). Both use the existing reservation and stop cost. Let y be the vector of n reserved means, s its sample SD and c the sample SD after removing the largest absolute deviation from the mean. The first switch checked s/√n ≤ 0.10 or c/√(n−1) ≤ 0.05 pp. The final check c/√11 ≤ 0.20 pp includes both, since removing that observation cannot increase sample SD and n ≤ 36. This is a scale diagnostic, not a confidence bound.

When selected, use the mean of all n scores with radius max(0.05, 2.58 s √(1/n−1/N)). For constant y = a, include [a−a/N, a+(100×20/36−a)/N] and clip endpoints to [0,100]. The numerical tolerance is 1e−12 pp. Otherwise balanced stays unchanged. For M3 a top-n squared deviation bound puts the full SE below 0.05 pp and no constant sample exists. Both switches always choose the same point and interval. Report coverage by actual stop. A Wilson lower bound measures assignment uncertainty conditional on the frame. The synthetic checks adjust within each scenario.

Use [the CLI](src/drift48.py) for live decisions and aggregate views. [Historical routing](src/drift48_history.py), [M3 and initial stress](src/drift48_study.py) and the [stress follow-up](src/drift48_follow.py) reproduce the separate tables.

## Selection at 36 boards

[Report](docs/en/selective48.md) · [Plan](validation/SELECTIVE48_PLAN.md) · [Calculator](src/selective48.py)

Use the existing external schedule. Let y be the full scores of the 36 reserved boards and z the first 24 assigned triple scores, all expressed in percent. At target 0.2 pp and stop 36, require either the drift48 mean route or sample SD(y)/6 strictly below 0.1388564073450889 pp with a 1e−12 tolerance. The latter threshold is the archived minimum at this target and stop. Preserve the old guard for constant y. At other stops the point estimate stays unchanged.

Rank the first 24 slots by decreasing squared deviation of z from its mean, breaking ties within tolerance by slot. Try the first slot alone if it explains at least half the sum, then the top two without that share constraint. Choose the first set J whose removal leaves sample SD divided by the square root of the remaining count at most 0.2 pp. With no qualifying set use the mean. Otherwise use the following equations with frame size N and the older balanced estimate b.

```text
j = |J|,   m = 36 − j,   M = N − j
c = sum(y[i] for i in J) / N + (M/N) mean(y outside J)
u = (M/N) sd(y outside J) sqrt(1/m − 1/M)
h = max(0.05, 2.4 u)
v = sd(y) sqrt(1/36 − 1/N)
w = 0.5 max(0, min(1, 3 − |b − c| / v))
```

Set w to zero if v is effectively zero or w |b − c| exceeds h. Report c + w (b − c) with interval [c − h, c + h] clipped to [0,100]. On nonconstant mean routes use the same radius rule with the full reserved finite-population SE. The design approximates near-certain inclusion of J. Its coverage is empirical.

For each cell, average signed errors before taking their absolute value and average squared errors before taking the square root. Summary rows weight cells equally. For natural stopping, first weight signed contributions by their ordinary frequencies. Separate conditional samples never change those weights. Within each stream use one-sided 95% Wilson bounds with Bonferroni adjustments over the supported stops. The existing within-scenario bounds use families of 8 for natural and 24 for stop rows. For each of 12 paired comparisons, compute normal intervals for the mean difference and sum of signed errors and the mean difference of squared errors, with two-sided adjustment over 36 contrasts. Matching nonzero signs of difference and sum favor the new absolute bias. A positive old-minus-new MSE difference favors its RMSE.

## Conditional rank adjustments

[Results](docs/en/align48.md) · [Validation plan](validation/ALIGN48_PLAN.md) · [Training](src/align48_fit.py)

At target 0.2 pp and stops 24 and 36 start with the selective48 output. Retain constant, balanced and XMC results. Order the 36 paid full scores from the end where the nearest neighbor is closer. Abstain on a tie within 1e−12, if neither gap is within 0.05 pp, or if the fourth and fourth-last values are less than 0.85 pp apart. Use ranks 1, 31, 34, 35 and 36 minus the sample mean. At 36 add the opposite extreme of assigned triples minus the mean, and the maximum absolute difference between assigned and full scores multiplied by +1 for ascending or −1 for descending order. At 24 both extra terms are zero. Add the dot product with the stop-specific coefficients to the reservation mean and clip to the previous interval.

Fit the active residuals using ridge with penalty 0.001. Impose a zero estimated signed error per training window after accounting for ineligible and clipped rows. For 24 use an unconditional linear proxy P with ascending ranks before eligibility, orientation and clipping. For a frame of N boards, the probability of the j-th smallest board being at rank r in a random sample of 36 is
`C(j−1,r−1) C(N−j,36−r) / C(N,36)`.
This gives the exact mean of P. The constraint sums signed errors on 24 stops and subtracts the sum of P minus its expectation over **all ordinary draws**, then divides by the number of 24 stops. At 36 use the conditional sample directly. Verify the clipped constraints after solving. This controls simulation noise in training. It does not guarantee zero bias in evaluation.

For natural bias diagnostics only, subtract the centered proxy after prediction using the evaluation frame. The baselines use the raw sample mean as proxy. Use unadjusted paired errors for the six primary comparisons with normal intervals adjusted over 18 contrasts as in selective48. Archived history requires the old routing checks. M3 additionally has a maximum fourth-to-fourth span below the threshold in each window.

## Estimation on other recording windows

[order48 report](docs/en/order48.md) · [Validation plan](docs/en/validation/ORDER48_PLAN.md) · [Weights](results/order48/weights.csv)

Choose training records 02–10 or 11–19 in advance. For each board compute the mean, minimum and maximum of its 36 pair scores. For each sample size n in {34, 35, 36}, draw 60,000 ordinary subsets without replacement within each subset. Sort each of the three columns separately and concatenate them into x. For source population mean μ, minimize `mean((wᵀx − μ)²) + 0.01 ||w||²` subject to `sum(w) = 1` and `wᵀE[x] = μ`. In each column, the probability of population rank j at sample rank r is `C(j−1,r−1) C(N−j,n−r) / C(N,n)` for ascending order. The expectation constraint applies before stopping, gating, reversing ranks or clipping.

Use the existing align48 orientation and eligibility checks at 0.2 pp. At 24 retain all 36 paid boards. At 36 omit the one or two influential positions selected by selective48 only from the point estimate. For descending order, reverse each column and exchange the minimum and maximum columns. Apply the corresponding weights for n retained boards and clip to the existing interval. Ineligible cases keep selective48. The interval, population reference and invoice still include the original design. The limit is 48 boards including reservations. The held-out records do not enter the final weight fit. Earlier design choices used both windows, and the tests share devices.

Compare four training and evaluation pairs at natural, 24 and 36 stops using matching draws. Apply the existing paired normal approximation with a Bonferroni correction over 36 contrasts. Report separate conditional draws only in the relevant stop. Preserve the original support counts when adding the separate check of five sparse cells.

## Calibration using a recurring low-score group

[Report](docs/en/band48.md) · [Protocol and amendment](docs/en/validation/BAND48_PLAN.md) · [Calibration](results/band48/ratios.csv)

For either the mean or median of the 36 pairs on each board, subtract the minimum pair value across the source to obtain distances x. Calculate R as the all-board average x divided by average x for 0.25 < x < 0.50 pp. Choose the source before prediction. At evaluation keep order48 eligibility, then orient all values using its sign. Recompute the minimum L and distances on paid boards only. Return to order48 with fewer than three boards in the band. Otherwise use `L + R × mean(x in band)` in the oriented coordinates. Reverse the sign when required and clip to the original endpoints.

A board votes for its largest incident average of eight pairs only if it is unique within 1e−12 and exceeds the median of its nine incident averages by more than 0.01 pp. Twelve votes for the same record select the median version. Before reversing the sign, add the weighted mean of board means minus medians. At 36 the original influential slots have weight 1/N each. Divide the remaining mass equally over the other paid boards. At 24 weight all 36 equally. The calibration creates no new observations.

Use the same paired tests as order48, with separate families for 12 primary and 24 secondary comparisons. In the separate 01–09 check, subtract zero-mean controls only from signed errors after scoring. The band48 control uses a fixed median rule, the evaluation population origin and the corresponding population band. Conditional on positive sample band size its sample average has expectation equal to the population band average. Substitute that average for zero members. Center the equally weighted residual too. Other estimates use the centered ordinary sample mean. Preserve raw RMSE. For selective48 versus band48 adjust four normal intervals across the raw and controlled bias sums and differences.

For drop_17 only, ordinary rejection yielded one event. Supplement it using `src/band48_rare.py`. Let W be exp(1.7 times the squared distance from 3.85) on an assigned triple, S the column sum excluding the board with the largest triple score, and H the weight of that board. Weight the 9! schedules by `product(S) × (1 + sum(H/S))` over the first 24 positions. Choose no special position with relative mass 1 or position j with mass Hⱼ/Sⱼ. Draw other positions independently with weights W excluding that board, and reject repeated boards. The surviving proposal mass per prefix and schedule is proportional to the product of W. With E the sum of the 24 squared distances, rejection of the first precision test requires E > 24 × 23 × 0.2² = 22.08. Thin by `min(1, exp(1.7 × (22.08 − 1e−9 − E)))`, complete uniformly without replacement and retain actual stops at 36. This cancels the proposal weights on the target event. A second seed replicates the result. A lower tilt of 0.1 on 11–19 is compared with ordinary rejection. All of this sampling is for scoring only.

## Repeated measurements at the original scale

[Report](docs/en/native48.md) · [Plan](docs/en/validation/NATIVE48_PLAN.md) · [Fitted summaries](results/native48/fit.csv)

For a follow-up on these 345 boards, use `src/native48.py --scope external --input PATH --total 345 --fit early` or `--fit late` with the assigned target and observed stop. Choose the source before observation. Early means 02–10 and late means 11–19. Every evaluation excludes its own source records. Some comparisons use a later window to predict an earlier one. These are retrospective tests. Each source contains nine reads on each of 345 boards. Panel identity is a study assumption. The raw update applies only to the balanced route. All earlier commands retain their behavior.

Let y be a board's mean over the 36 pairs. A record's incident mean a is its average over eight pairs. Each board votes for its unique highest a (tie tolerance 1e−12) only if its advantage over the median of the nine exceeds 0.05 pp. A unique winner with at least n/3 votes among n reserved boards activates the adjustment. For that record on each board set d = (a − y)/3.5, otherwise d = 0. Thus z = y − d equals the mean of the other 28 pairs on detection, since 36y = 8a + 28z.

On the source, compute μ = mean(y), β = mean(y given 1.5 < y < 3) and M = mean(h(y)), with h(x) = clip(x, 0, 9)^2.5. In the paid prefix let B contain indices with 1.5 < z < 3. The proposal in percent is

```text
μ + (μ/β) sum_B(z − β)/(24 + |B|) + clip(mean(d) M / max(1, mean(h(z))), 0, 1)
```

Here 24 is a shrinkage constant. Moment weighting compensates for shifts in the observed score mix. No change is made to the underlying board scores or evaluation mean. Only on detection, translate the prior interval to the proposal, keeping width w and clipping its lower endpoint to [0, 100 − w]. Clip the point to the resulting bounds. The unweighted control sets the moment ratio to one. Both controls are point comparisons only.

The separate `--compressed` option operates on the SD 0.50 pp simulation. On the band mean route mix the band estimate with order48. Fit the share on 20,000 ordinary source assignments. With band error e and rank minus band v, the share is 0.5 clip(−sum(ev)/sum(v²), 0, 1). Other routes and endpoints stay fixed. In the six-case diagnostic decompose signed bias into source ratio times target band mean distance minus target all-board mean distance, plus the remaining signed error. Target ratios are computed after scoring.

For target 0.2, 0.3, 0.4 or 0.5 pp reserve n = 36, 30, 24 or 24 boards respectively. A stop k pays for max(n,k) boards and 9n + 3 max(0,k−n) reads. The 24 and 36 raw samples use conditional assignments. Natural and 48-board raw cells use uniform draws. For each method use Bonferroni one-sided Wilson bounds within 80/240 natural/stop cells for raw, 8/24 for held and 20/40 for compressed. Only primary rows enter those families. Paired normal intervals for the signed error sum, difference and MSE gain use 3 times the total number of paired cells in the corresponding phase. Support for lower absolute bias requires the first two intervals to exclude zero on the same side. Joint support additionally requires positive MSE gain. These quantify assignment uncertainty conditional on a fixed panel.

## Screened historical archive

[Report](docs/en/lean48.md) · [Plan](docs/en/validation/LEAN48_PLAN.md) · [Reference use](results/lean48/history.csv)

This retrospective rule requires the same 345 physical boards in both windows. Use separate source and target records. Read positions 1, 5 and 9 from the historical nine. The three pairs have zero-based indices 3, 7 and 29 in the full lexicographic list. With all three below 3%, h is their mean. Otherwise h is the average over all 36 pairs. Preserve the board mapping. Use d and z from the native48 vote above, computed from the current paid prefix only.

```text
P = mean_reserved(min(h,9)^2.5) / max(1e-12, mean_panel(min(h,9)^2.5))
T = mean_reserved(clip(h-5,0,2)) / mean_panel(clip(h-5,0,2))
w = 0.8 min(P,1)
A = max(0.1, P + w (T-P))
point = mean_panel(h) + 0.25 mean_reserved(clip(z-h,-0.1,0.1)) + clip(mean_reserved(d)/A,0,1)
```

If the denominator of T vanishes use P for T. Take the balanced route width from selective48, center on the new point and translate within [0,100] before clipping the point. Other routes are outside this comparison. No call to the full native48 fit is needed for live calculation. Keep the previous reservation and continuation costs. Count historical records separately. A 3% threshold on a pair rate is equivalent to three percentage points above zero.

For local JSON inputs replace the two sample filenames below with the recorded files. The historical file is an array of 345 objects containing a unique integer `board` from 1 through 345 and `pairs_pct` in pair order (1,5), (1,9), (5,9) for a short row or all 36 pairs for an expanded row. Use percent units throughout. The current file follows the center48 format with `prefix` and `continuation_pct`. Add the matching `board` to every reserved row alongside `triple`, `pairs_pct` and `mismatches`. Retain the original assignment order and use the observed stop. The program checks distinct identifiers and the triple design. Verification of physical identity and non-overlap of recording windows requires acquisition metadata.

```sh
python3 src/lean48.py --schedule --total 345 --target-rmse 0.2 --seed 24 --format json
python3 src/lean48.py --scope external --total 345 --target-rmse 0.2 --stop 48 --reference-file history.json --input current.json --format json
```

For each comparator the paired contrasts use 320 raw cells, 32 previously held and 32 new cells as separate families. The 46 keys come from the previous assignments. The separate 30,000-draw check was selected after the primary comparison and uses conditional seed 54007001 at target 0.3 and stop 24. It has a single paired comparison and never enters any aggregate.

## quota48 with a known inventory

[Results and CLI examples](docs/en/quota48.md) · [Frozen plan](validation/QUOTA48_PLAN.md) · [Inventory order](results/residual48/audit.csv)

Use the registered order of RTNV boards, numbered 1 through 345. Pool IDT into one stratum and REA into one. Each remaining part forms its own stratum. Use a random seed chosen before seeing the data. Draw three distinct pilots P uniformly and compute the sample standard deviation of their nine-record scores. The first k in 24, 36 satisfying SD ≤ target × √k is the nominal size. Otherwise take 48. This pilot heuristic replaces the earlier sequential rule. Full reservations n are 36, 30, 24, 24 at targets 0.2, 0.3, 0.4, 0.5 pp respectively.

```text
b = max(n, k)                        records = 9 n + 3 (b - n)
Yhat = (sum_{i in P} y_i + sum_g M_g mean(z_g)) / 345
V(P) = sum_g M_g² [(1/q_g - 1/M_g) S_g² + c_g W_g / q_g²] / 345²
B(P) = max(0, (sum_g M_g S_g)² / (b - 3) - sum_g M_g S_g²) / 345²
```

After removing the pilots, stratum g has M_g boards. Draw q_g uniformly without replacement, choosing c_g at random within that sample for three records each. A full score y averages all 36 pair rates. Observed z uses y or the average of the three pairs in a uniformly drawn triple. All 36 pairs are equally likely to enter, so the conditional mean of z for a given board equals y. The pilot totals are exact, and each residual sample mean is unbiased conditional on P. The law of iterated expectation gives unbiasedness within each decision and paid count.

For the evaluator, S_g² is the finite variance of remaining y values with denominator M_g − 1. W_g is their average within-board variance across the 84 equally likely triples. Independent triple draws add c_g W_g / q_g² to stratum-mean variance. Taking the square root of the average V(P) estimates design RMSE. Dropping that nonnegative noise and applying Cauchy–Schwarz with sum q_g = b − 3 gives the diagnostic variance bound B(P). Both use unseen scores only in retrospective checks, after sampling has been fixed.

The frozen plan minimizes projected variance by dynamic programming on integer counts of full and short boards, with positive support in each stratum. It substitutes original sizes and mean dispersions over four development windows. The radius uses 2.25 times the largest projected standard deviation among those windows, rounded up to 0.01 pp. The even control instead cycles through strata, with radius 4.5 / √(b − 3). Clip both intervals to [0,100]. These are empirical radii.

The supplementary paid-count analysis uses seed 60007001 + window index to draw 6,000 assignments satisfying k ≤ 36 at the 0.2 pp target. This accounts for the two decisions sharing one actual count. Use 11 paid cells per window for multiplicity correction, separate from 12 nominal and four natural cells. The bound and paid-count checks were added after scoring and leave the estimator unchanged.

## Ordinal subgroups in block48

See the [comparison and live examples](docs/en/block48.md), [protocol](validation/BLOCK48_PLAN.md) and [counts](results/block48/plans.csv). Retain the quota48 pilot law, reservations, target and conditional variance formula above. Replace g by the residual subgroups selected in the plan. In each group a/c means full and short counts. The stored ranges use numeric Chip suffixes. In first_i or last_i, divide the side at or below i or the side above i by parity respectively. The other side comes first, followed by the even and odd groups. Unsplit groups retain file order.

Build candidate allocations within a part by dynamic programming over full and short counts. Minimize the sum of projected variances across the four development windows, combining part-level solutions in a second program at the requested totals. A part may receive at most 12 nonpilot boards. Initial groups contain at least two chips and have positive sampling support. When the pilots leave too few chips, move surplus short slots first, then full slots, to the largest available capacity in that part, breaking ties by group order. A fully observed subgroup with no residual members contributes only through its pilots. For a singleton residual use zero between-board variation. Because the adjustment uses only the pilots, both conditional unbiasedness and the within-group variance formula carry over. The earlier 15-stratum lower bound need not hold for different partitions.

Cap the interval radius at the previous radius for the same reservation and paid count. Before capping, multiply the highest projected development SD by 2.4 and round up to 0.01 pp. Compare paired squared errors using the standard error of the within-draw difference. The upper limit uses a normal quantile at 1 minus 0.05 divided by the phase-specific number of cells. Score coverage with the same families as quota48. In the permutation stress report the conservative raw-window Wilson family sizes remain 240 nominal and 220 paid. Results without perturbations use 20, 2 and 2 windows separately. The ordinary draw, conditional draw and separate paid-36 pilot streams use the quota48 seeds plus 3,000,000 times the repeat index. Within-part ranks and triple indices use the independent NumPy seed vector [64007001, repeat, 100 × window + target index, permutation]. Index targets in ascending order from zero.

The [component check](results/block48/precision.csv) separates between-board variance and short-read noise after the sample is fixed. Neither full-frame term reaches the estimator. The live default is quota48 because the ordinal design depends on the original mapping. The operator must check physical identity externally.

## External repeatability and allocation sensitivity

The [report](docs/en/external51.md) separates applicability from [sampling diagnostics](results/external51/diagnostic.csv). No prior model was fitted or resized. Each input matrix holds 36 pair mismatch percentages for each entry. A sum of ones times zeros over bit positions verifies each row sum. Uniform bit sampling with replacement gives a binomial count with 128 trials and success probability equal to the full pair percentage divided by 100.

For the exploratory mixed experiment let N = 51, with three pilots measured in full. After any pilot triple, let M_g be residual group sizes, q_g the numbers drawn uniformly without replacement and b the total paid count. Allocate at least one draw per group, then maximize (b−3)M_g − 48q_g at each remaining slot, subject to capacity and breaking ties in source order. The ungrouped case has one group. Permute the b−3 slots uniformly. Of these n−3 use all nine records and the remaining b−n use independent uniform triples. Charge 9n + 3(b−n) records. Each entry's triple score averages three pair scores. Its expectation equals the nine-record mean because every pair appears in seven of 84 triples.

The estimator sums the three pilot means and the residual sample totals multiplied by M_g/q_g, then divides by N. For each pilot set the conditional expectation is the full-frame mean. This remains true given any event determined by the pilots. A post hoc diagnostic integrates the following conditional variance over all eligible pilot sets, then takes a square root per cell. S_g² is the residual variance of entry means with divisor M_g−1. V_g averages the per-entry variance over all 84 triples with divisor 84.

```
sum_g (M_g/N)^2 [(1/q_g - 1/M_g) S_g^2 + (b-n)/(b-3) V_g/q_g]
```

The first term accounts for entry selection and the second for short readings. Interval coverage is simulated. A cell's empirical absolute bias is the magnitude of its signed mean error. Aggregation gives each evaluable cell equal weight. The overall view retains the separate phase-specific multiplicity adjustments and keeps unresolved cells in the denominator.

## Confidence intervals from the current sample

See [the transfer report](docs/en/flex48.md) and [live implementation](src/flex48.py). The live calculation needs only the inventory sizes and the scheduled pair percentages. Pilots and reservations use the previous decision rule. For every nonempty residual group sample at least two units or all remaining if fewer. More than ten groups are pooled at the outset so the minimum always fits. The weight of an observed residual unit is M/q, for M remaining and q sampled. Divide the sum of the weighted scores and the three unweighted pilots by N. A single group is sufficient.

For a group with c short readings, let s² be the sample variance of all q observed scores. Use zero for a singleton census. Let W be the average of q within-unit estimates. A long observation gives the population variance over all 84 triple averages. A short observation gives 8/9 times the sample variance of its three pair scores. The latter is a proxy that need not bound an individual draw. If the true average triple variance is V, the expectation of s² given counts and pilots includes cV/q. The within term below complements the finite-population correction to avoid counting that contribution twice. Let s_all² be the unweighted residual sample variance and n the long reservation.

```
between = sum_g M² / N² * (1/q - 1/M) * s²
within  = sum_g M * c * W / (q * N²)
pool    = ((N-3)/N)² * (1/(b-3) - 1/(N-3)) * s_all²
h       = (2.65 + 1.25*(b-n)/(b-3)) * sqrt(max(between,pool) + within)
```

The pool term is an empirical floor. The multiplier is a development choice. Clip point ± h to [0,100]. Below 48, draw six independent uniform pairs per unit with replacement and average the unit means. Use three times the square root of the sum of within-unit sample variances divided by 6N² under the root. A zero estimated variance gives no interval. For example, a single unseen unusual unit can be missed with probability 1−q/M. This limits extrapolation to new source mixtures.

## Reducing excess coverage

[Report](docs/en/radius48.md) · [Implementation](src/radius48.py). Keep the preceding estimate, standard error, reservations and stopping rule. For N ≥ 48 use the paid count b and full reservation n.

```
f = (b - 3) / (N - 3)
g = clip(3 - 4 * between / pool, 0, 1)   (pool = 0 → g = 1)
z = 2.65 + 1.25 * (b - n) / (b - 3)
z0 = 1.96 + 0.5 * (1 - f)^2
h = (z0 + sqrt(f) * g * (z - z0)) * sqrt(max(between, pool) + within)
```

Since both weights are in [0,1] and z0 ≤ z, the interval is nested in flex48 even after clipping. Inclusion can only decrease on a matched draw. For N < 48 use 2.35 in place of 3 with the previous six-pair design. Zero estimated variance remains unresolved and counts as a miss. These multipliers are empirical. The adjusted Wilson limits quantify Monte Carlo uncertainty at each fixed frame and event.

## Mixed groups and low variance

[Report](docs/en/blend48.md) · [Calculator](src/blend48.py) · [Simulation](src/blend48_design.py). Retain the previous sampling design. Write B, P and W for between, pool and within above. Here z denotes the **final** radius48 multiplier and z0 its base. For shape only, use the scores of all sampled entries including the pilots. Divide both of the following quantities by the sample standard deviation across all scores. D uses the square root of the median of group sample variances. L uses the unweighted population standard deviation of the group means after excluding the group with largest sample variance.

```
C(x) = min(1, max(0, x))
r = B / P                 f = (b−3) / (N−3)           a = n / b
u = C(8D−3) if n = b else 0
v = C(6L−1)
c = (1−u) [0.10 v C(2r) a + 0.05 C(5r−4)]
g = (1−u) 0.08 C(6f−3) C(5(0.9−r)) (1−v) a⁴
h = [z − u(z−z0)] (1−c+g) sqrt(B + (1−0.9u) max(P−B,0) + W)
```

For three or more groups require two observations in each group, positive overall spread, P > 0 and a unique largest sample variance. Treat differences within 10⁻¹² times the larger of overall and largest group variance as ties. Otherwise retain radius48, including for two groups. For one group with only complete readings use 0.99 times the former half-width. Below 48 units replace 2.35 by 2.25 for the six-pair design. Clip at 0 and 100. Zero estimated variance is unresolved. These empirical constants have no universal coverage guarantee.

## Asymmetric intervals from observed upper-tail scarcity

[Report](docs/en/upper48.md) · [Calculator](src/upper48.py) · [Experiment](src/upper48_batch.py). Retain the blend48 estimator and its fallback policy. Use this rule when the group profile is available, b < N, N ≥ 48 and P > 0. For each of the b measured entries including pilots, average its assigned pair percentages. Standardize these b scores using their unweighted mean and sample standard deviation. Let z₁, z₂ and m be the largest, second largest and median of the standardized scores. R = B/P and D is the normalized typical group spread above. H denotes the previous half-width before endpoint clipping. G denotes the same quantity with the additive protective term g removed, retaining the cut c. I denotes the indicator. The two margins are distances from the unchanged point estimate.

```
f = (b−3)/(N−3)
A = I[z₂ ≤ 1.5 and m > 0.2 and R < 0.8]
upper = H [1 + 0.20 A (1−f)² − 0.20 I[m < 0.1]]
lower = G [0.95 − 0.15 A − 0.06 I[z₁ ≤ 2 and D < 0.375] − 0.12 I[R < 0.65 and b > n]]
interval = [max(0, estimate − lower), min(100, estimate + upper)]
```

A is an empirical flag. Ineligible observations retain the previous interval with a null flag. Zero estimated variance remains unresolved. The legacy multiplier and standard error fields describe the symmetric starting interval. Use the reported endpoints for coverage. The matched-length control moves the interval as close to centering on the estimate as [0,100] permits. The complete reference ranks enter only the retrospective assessment.

## Selecting the alert by measured count

[Protocol](validation/GATE48_PLAN.md) · [Report](docs/en/gate48.md) · [Audit tables](results/gate48/)

The input to [gate48](src/gate48.py) is the upper48 survey. Let b be the greater of the pilot decision and the reservation. The old flag A and standardized median m are evaluated only on eligible observations. With b in {24, 30, 36} use upper48. With b = 48 omit both terms multiplied by A. Leave all fallbacks alone. The enable list follows the sign of recoveries minus losses from turning on the alert for each paid count in development stream 5. The list is fixed before testing.

For a visible interval [L, U] and estimate x after this choice, return [L + dL(x − L), U − dU(U − x)]. When A is true, including a suppressed alert, dL and dU are zero. For eligible observations with A false and m < 0.1 use (0, 0.1875). For the remaining eligible observations use (0.05, 0.10) at b ≤ 30 and (0.05, 0) otherwise. These empirical fractions apply after clipping to [0, 100]. The upper fraction 0.1875 reduces an unclipped 0.80 margin multiplier to 0.65. All versions use the original estimate and schedule.

The [support calculation](src/gate48_support.py) is diagnostic. For each pilot triple that selects 48, let M, K and q be a group's remaining count, remaining top-ranked count and quota. Compute p(j) = C(K,j) C(M−K,q−j) / C(M,q) for j = 0,1. In the product of the group polynomials p(0) + p(1)z, sum coefficients through degree one minus the number of top entries in the pilot, taking zero for a negative cutoff. Average over compatible triples. This probability conditions on stopping, without a further eligibility filter.

The [paired audit](src/gate48_audit.py) counts an observed change D of +1 for a recovered interval, −1 for a loss and zero otherwise. For k equally weighted paid cells, the assignment standard error of the mean change in percentage points is 100 sqrt(Σ s²(Dᵢ)/nᵢ)/k. This treats the separate random assignments as independent conditional on the fixed frames. It does not measure between-device or between-lot uncertainty. Detector totals use only the paid view. A suppressed alert contributes no positive prediction and the corresponding sparse event remains in the denominator of recall.

## Separate alert and margin decisions at 48 boards

[Protocol](validation/DUET48_PLAN.md) · [Report](docs/en/duet48.md) · [Tables](results/duet48/)

[duet48](src/duet48.py) inherits the gate48 survey, fallback rules and all estimates below 48 paid boards. For eligible draws at 48, use the visible margins of gate_only around estimate x. Let A be the original upper48 signal, m the standardized sample median and H the original blend48 half-width before clipping. The new features are computed as follows.

1. Let sᵢ be board i's mean observed score. For group g let n_g be its observed size. Compute B = Σ_g n_g (mean_g − mean)² / Σᵢ (sᵢ − mean)² using all 48 scores including pilots. This is the share of sample variation explained by group means.
2. Each fully measured board contributes nine offsets. Offset r is the mean of the eight pair scores involving record r minus that board's mean over all 36 pairs. Average these offsets across the fully measured boards, including pilots. Divide the largest mean offset by the sample SD of the 45 nonpilot scores to obtain J. The records must be aligned across boards.
3. At the maximizing position, C is the proportion of full boards with a positive offset. Use the largest such proportion when positions tie. Offset ties and positive comparisons use a tolerance of 1e−12 pp.

At 48 require A, B ≥ 0.55 and J ≥ 0.20 for an alert. Add 0.20 (1 − 45/(N − 3))² H to the upper endpoint on applied alerts. The lower margin is independent of this flag. Apply proportional cuts to the visible margins according to this table. A value within 1e−12 below a new inclusive cutoff is treated as equal. The strict test at 0.15 is complementary.

| Region | Lower fraction | Upper fraction |
| --- | ---: | ---: |
| m ≥ 0.10 and J ≥ 0.25 | 0.20 | 0 |
| m ≥ 0.10 and J < 0.15 and C < 0.75 | 0 | 0.25 |
| m < 0.10 | 0 | min(0.25, max(0, 5 × (0.075 − m))) |
| Otherwise | 0 | 0 |

For margins L and U and fractions dL and dU, the result is [x − L(1 − dL), min(100, x + U(1 − dU) + addition)]. Alert-only uses the gate48 cuts with the addition. Trim-only uses the table without the addition. Only a lower cut can coincide with an alert. The observed coverage interaction is the joint minus trim-only rate less the alert-only minus gate48 rate. Zero is expected from the separate endpoints and does not establish statistical independence.

The [audit](src/duet48_audit.py) identifies the 160 cells using stream 6, paid 48 and gate48 width greater than upper48 by more than 1e−12 pp. It carries frame, window and target to streams 5 and 7. In the matched analysis each affected cell has equal weight after averaging its neighbours with eight shared records and the first record present. For signal totals, count the paid view once. The earlier 7,871 cases compare gate_only with gate48 in stream 5. Recovery is computed on these very same assignments. All gains and losses against gate48 are counted separately. The paired assignment standard error uses the gate48 formula above. Columns measuring the new cuts and record diagnostics in the signal table apply only at 48.

## 48-board group tail and upper-limit recovery

[Report](docs/en/recall48.md) · [Protocol](validation/RECALL48_PLAN.md) · [Calculator](src/recall48.py) · [Paired checks](src/recall48_audit.py)

The point, reservation and stopping decision are those of duet48. At 48 paid units with a valid mixed-group profile and an incomplete frame, let G be the unique group of highest observed sample variance. Standardize every measured score by the mean and sample SD across all 48. Let a and s denote the mean and second largest standardized score in G. Use the actual short measurements where applicable. The new alert A requires at least two unobserved members of G and at least one of the following conditions.

- The duet48 alert fired.
- s < 0.40.
- a < −0.95.

The group-size condition is a heuristic for a concentration of extreme scores. Extreme units can also belong to different groups. The rule also retains the earlier record alignment requirement. No frame ranks or pilot-exclusion errors enter the predictor.

Let x be the point, m the standardized median, r the ratio of the between-group sampling variance term to the pooled term, and L and U the visible left and right margins without an alert or additional cuts. Set dL to the old lower cut, raised to 0.32 if m ≥ 0.10 and r < 0.70. Set dU = min(0.35, max(0, 5(0.075 − m))). The interval is [max(0, x − L(1 − dL)), min(100, x + U(1 − dU + 0.05A))]. A new alert has a positive increment even if the original trigger was false and U is positive. Clipping at 100 can absorb the increment. Threshold comparisons use 1e−12 at the new boundaries, including 0.10 for the base upper radius. Historical comparators retain their original calculations.

The four variants cross old or new alert policy with old or new cuts. The alert policy changes both activation and size. Each paired gain or loss is an indicator difference on the same draw. Coverage changes use equal cell weights. Detector metrics pool paid draws once. An empty denominator is undefined. The sparse label means that at most one of the three highest full-frame scores was measured in the 51- or 57-unit frame. Ties use stable frame order. The old rejection counts proceed in order through the original trigger, the group share and the record peak. The new group gate is evaluated separately. Among additional flags the second-score branch takes precedence over the group-mean branch.

The [supplement](src/recall48_tail.py) repeats the 57-unit draws to score coverage within the post-prediction label. For each pilot triple leading to 48, the probability of omitting every unit in a specified subset is zero if a pilot belongs to that subset. Otherwise multiply (u − j)/(v − j) for j from 0 to k − 1 within each group, with v nonpilots, u omissions and k specified members. An infeasible subset has probability zero. Sum the three pair omission probabilities and subtract twice the triple probability, then average over eligible pilot triples. In the 51-unit frame the omissions by group are (1, 0, 1, 1). At least two top units must be measured in every tested window. This diagnostic checks sampling and defines no production feature. Coverage within the sparse label is exploratory and distinct from the prespecified stopping-count criterion.

## Conditional margins and sparse protection

[Report](docs/en/recover48.md) · [Protocol](validation/RECOVER48_PLAN.md) · [Scalar code](src/recover48.py) · [Fitting](src/recover48_fit.py) · [Audit](src/recover48_audit.py)

The estimand remains the finite-frame mean across devices and record pairs. Let x be the previous design-weighted point estimate. In the paired experiment decompose truth − x into (truth − x_full) + (x_full − x). The first term measures the contribution of board selection with complete scores, the second the contribution of shorter readings on those same selected boards. Both use the original pilot handling and weights. The full scores are available only for offline labeling and diagnostics. Component means among misses are conditional descriptions.

The classifier targets at most one observed device among the top ceil(0.05 N) full scores. The regression target is (truth − x)/s, where s is the original flex48 standard error, the square root of max(B, P) + W. The production rule reads two frozen tree ensembles per paid count from [portable coefficients](validation/recover48.json). It needs no reference scores at runtime. Both ensembles were fitted to historical labels. We round numerical inputs to eight decimals. Training uses single-precision feature and response storage. The fitted score is a ranking statistic with no probability calibration claim.

The 18 inputs use observed scores only. For the unique highest-variance group, use the number unmeasured, standardized mean, four highest standardized values (−50 for absent positions), and standardized sample variance. Add the largest standardized value outside the group, overall standardized median, B/P, and the largest mean record offsets in the fully read prefix and its group subset. Divide offsets by the observed sample SD and use zero for an empty subset. With the outside mean as denominator, include the group's zero count, mean relative score, sum of positive excesses over 0.9 in relative units, and overall SD divided by that mean. Finally include the design-weighted point minus the simple mean in SD units, and the full reservation. Positions must remain aligned. Use recall48 when its group diagnostics are unavailable, when the outside mean is zero or when relative SD lies outside [0.18, 1.05].

| Paid boards | Lower coefficient a | Upper coefficient b | Upper increment c |
| --- | ---: | ---: | ---: |
| 24 | 0.62 | 0.85 | 0.25 |
| 30 | 0.60 | 0.85 | 0.35 |
| 36 | 0.77 | 1.28 | 0.87 |
| 48 | 1.10 | 1.50 | 1.90 |

For regression output r and classifier score p, the left margin is s max(0.25, a − r). The right margin is s max(0.25, b + r + c I[p ≥ 0.02]). If the previous lower cut at 48 was 32% and r ≤ 0, take the maximum of this left margin and that of duet48. Clip the endpoints to [0,100]. Issue the displayed alert for p ≥ 0.50. The CLI exposes s in `interval_se_pp`. The inherited `se_pp` stays available for comparison. The reported point, sampling schedule and costs are unchanged.

Both conditional views retain the previous planned family sizes. For sparse subsets apply the same one-sided Wilson procedure using the number of sparse draws as the denominator. The audit reports empty cells separately, pooled coverage weighted by sparse counts, the unweighted mean across nonempty cells and the worst cell. Detector rates and paired gains use only the paid view. Source composition can be inferred indirectly from the number of omissions. Extra windows overlap training devices and were consulted for empirical tuning. A new assignment stream tests repeatability within this scope.

## Conditional residual quantiles at 48 boards

[Report](docs/en/tailfit48.md) · [Validation plan](validation/TAILFIT48_PLAN.md) · [Frozen model](validation/tailfit48.json)

The new interval applies only at 48 paid boards with an active recover48 prediction. Let μ be the finite mean over all devices and 36 record pairs per device, m the paid estimate, s the pooled standard error in `interval_se_pp`, and r and p the previous signed prediction and risk score. The training target is z = (μ − m) / s − r. A 55-tree histogram gradient boosting model estimates its conditional 0.98 quantile q from the existing 18 features plus r and p. The model uses at most 12 leaves per tree, a learning rate of 0.15, L2 penalty 1 and random state 75. We used stream 9 with 392,000 assignments from 49 windows per frame. The new stream reuses devices and record combinations.

Let u be the largest mean position offset among fully measured devices, divided by the SD of all paid scores. The lower coefficient a is 0.75 if u < 0.20 and 0.50 otherwise. The unprotected upper coefficient is h = min(3.40, 1.32 q + min(0.60, max(0, q − 0.80))). With the inherited lower floor F, the endpoints before clipping to [0, 100] are

- L = m − max(F, s max(0.25, a − r)).
- U = m + s max(0.25, h + r) for p < 0.02. For p ≥ 0.02 use the exact prior upper endpoint with coefficient 1.50 + r + 1.90.

The CLI reports q as `upper_quantile_se` when active. The 0.50 alarm threshold, m and the design are fixed. Using a conditional quantile for one side gives no exact two-sided guarantee. Bounds on coverage measure assignment uncertainty on these frames. They do not include uncertainty from changing the devices or tuning the rule.

For diagnostics compute m₉ on the same selected IDs and weights using all nine readings after prediction. The signed error μ − m equals (μ − m₉) + (m₉ − m). Report the means of these two terms on the paired upper losses, where recall48 covered μ and the recover48 upper endpoint fell below μ. This conditional decomposition holds the selection fixed. It does not estimate a population effect of shortening measurements.

In the raw `signals.csv` table, interpret `past_low_peak` and `past_quantile_sum` only for rows with `boards=48`. The frozen simulator skips these calculations on earlier paths and uses zero placeholders. During publication the audit blanks both diagnostics below 48 and in summaries mixing different counts. This reporting step leaves predictions and counts of misses intact. Filter to `group=paid` for assignment counts. The `before` and `applied` columns reuse the same decision by construction. The stream 9 replay also checks those counts against the archived recover48 results.

## Allocating the two margins at 48 boards

[Report](docs/en/sides48.md) · [Validation plan](validation/SIDES48_PLAN.md) · [Weights and feature scaling](src/sides48.py) · [Calibration](src/sides48_fit.py)

Use the same m, s, u, r, p, q, F, a and h as in tailfit48. Keep that entire interval unless the paid count is 48 and the previous residual model applies. The sampling plan, m, and both risk thresholds stay fixed. Neither the frame name nor the full set of scores enters the live calculation.

For p < 0.02, form a vector of bounded features from r, q, u, the standardized median, the variance ratio, the number reserved for full readings, and summaries of the group with the highest sample variance. These include the two largest standardized scores in that group. Divide each score in the group by the mean outside it, then use the mean of those ratios and the sum of their positive excess over 0.90. Also use the overall SD divided by the outside mean. Include an intercept. Clip each scaled feature to [−2, 2]. Clip the two linear predictions to [−0.12, 0.25] and [−0.35, 0.28] respectively to obtain d and e. With t = max(0, d + e − 0.10) / 2 use A = a + d − t and H = min(2.70, h + e − t). The cap on the sum limits expansion while allowing width to move between sides.

For p ≥ 0.02 set A = 0.25. Use H = 3.25 if u < 0.20, otherwise H = min(3.40, 1.20 + 1.30 q). Keep the alert threshold at 0.50. Protection can therefore be active without an alert. In either branch use the following endpoints.

- L = max(0, m − max(0.75 F, s max(0.25, A − r))).
- U = min(100, m + s max(0.25, H + r)).

The CLI reports 0.75 F in `lower_floor_pp` on this path and F in `tailfit48_lower_floor_pp`. When `adjusted_margins` is false the original fields retain their previous values.

For the fit, take the first 1,000 assignments per cell of stream 10 from the 5,000-draw first block. Two frames, 49 windows per frame and four targets give 392,000 rows. Approximate each tail indicator with a logistic curve of scale 0.035 in standardized residual units. Minimize a penalized loss with L-BFGS-B. Per cell the loss penalizes tail disparity, departures from 0.014 total misses, further excess above 0.023, and a width reduction below 0.005 pp. Include penalties for mean width and squared weights. The fit uses 0.80 F and the previous upper cap. Round weights to hundredths and remove the positive hinge in r and the lower reservation slope. We chose these simplifications, 0.75 F and the caps using development draws across all windows. Refitting reconstructs the rounded coefficients. Stream 11 tests the resulting fixed rule against 95% coverage.

For prior lower losses use m − μ = (m₉ − μ) + (m − m₉). A positive value raises the estimate. This reverses the sign convention of the previous upper-loss diagnostic. Let lᵢ and hᵢ count references below and above the interval in cell i, out of nᵢ assignments. The pooled gap in percentage points is 100 |Σ(lᵢ − hᵢ)| / Σ nᵢ. The equal-cell gap is the mean of 100 |lᵢ − hᵢ| / nᵢ over nonempty cells. Compute both again using only sparse assignments. Different directions can cancel in the pooled gap. Use the paid view once for all counts and analyze the two conditional views separately for coverage.

## Calibrating both tails within measurement conditions

[Report](docs/en/within48.md) · [Plan](validation/WITHIN48_PLAN.md) · [Model](validation/within48.json) · [Estimator](src/within48.py) · [Refit](src/within48_fit.py)

Only an active sides48 calculation at 48 paid boards changes. Keep its point m, standard error s, signed prediction r, risk p, upper residual quantile q and standardized record peak u. Use the same paid readings. In a sampling group g let M be the number left after the three pilots and Q the number sampled from those M. For each short board with assigned triple T, average the difference between the three-pair mean for T and the complete 36-pair mean on the fully read boards in g. Use zero when that group has no complete reading. Weight each difference by M/Q, sum and divide by N s to obtain `matched_se`. This statistic uses the positions chosen for the short board and the measured values of its peers. The CLI reports the earlier margin floor separately. The new interval replaces that floor with its own minimum on each side.

The 34 inputs include the 18 recover48 summaries, r, p and q, plus 13 features derived from the measured triples and full records. They include the matched effect, its positive and negative extremes, the two largest noise estimates for each reading length, the standardized score of the noisiest short board, the maximum standardized score by length, mean short score in SD units, short noise root mean square relative to SD, and s relative to SD. The noise estimates are the square roots of the flex48 variance components for individual readings. Quantile trees receive single-precision inputs on both live and vector paths.

Let z = (μ − m) / s − r where μ is the finite reference mean. Fit A to the conditional 0.98 quantile of −z and B to that of z. Both histogram gradient boosting models use 90 trees with at most 16 leaves, learning rate 0.12, L2 penalty 1 and random state 75. The first 1,200 draws per development cell give 470,400 training rows. Calibration uses the first 5,000 including those same rows, plus 174,655 sparse draws from the following four blocks of mix57 for the sparse term. This is in-sample calibration. The stream 12 test was kept separate.

The four linear adjustments d, f, h, j use the 24 terms in `terms`, each clipped to [−2, 2]. Write C(x, a, b) for clipping x to [a,b]. Use the following coefficients before the signed prediction.

- For p < 0.02 use L = max(0.08, A [C(1.15 + d, 0.86, 1.75) − 0.028]) and H = B [C(1.15 + h, 0.86, 1.75) − 0.009] + 0.22 C((p − 0.002) / 0.008, 0, 1).
- Otherwise use L = max(0.08, 0.65 A + C(f, −0.27, 0.50) − 0.015). Set H = C(3.40 − 3 max(u − 0.10, 0) + j, 1.15, 4.20) + 0.03 − C(max(4(1 − q), 8(u − 0.26)), 0, 0.80).
- The interval extends s max(0.25, L − r) below m and s max(0.25, H + r) above m, clipped to [0, 100]. The uncalibrated control substitutes A and B directly for L and H.

For fitting, use logistic approximations of the two tail indicators, with the exact near-tail selection and smoothing scales in `optimize`. The objective penalizes squared within-cell differences in miss rates, departures from total miss targets, excess misses, departures of the mean rates from the development targets and squared weights. The all-draw and sparse terms use total miss targets of 1.17% and 0.45%, disparity weights 4 and 3, and relative objective weights 1 and 1.5. The mean signed lower-minus-upper gap targets are 0.04 and 0 pp. These are surrogate parameters. The coverage requirement is 95%. Round fitted weights to thousandths. Choose the final intercept changes and protected upper reduction on stream 11. The optimizer uses one row per development condition for each population. Prediction uses no cell labels or sparse ranks.

For the historical comparison at 48 paid boards, apply changes to the earlier upper endpoint in sequence. The four successive differences in upper miss counts sum to the net change, and depend on order. Separately count individual gains and losses. On upper losses, the signed error is μ − m = (μ − m₉) + (m₉ − m), holding selected IDs and weights fixed. Freeze historical sparse membership by source, record combination and target. The 225 cells selected by deterioration are subject to selection effects. Compare methods within the same new stream on those cells, the complementary 71 and all 296 cells.

## Partial lower protection and the largest conditional gap

See the [report](docs/en/limit48.md), [fixed plan](validation/LIMIT48_PLAN.md), [coefficients](validation/limit48.json) and [fitting code](src/limit48_fit.py). The target is the mean complete score on the finite set of boards. All sampling, billing, point estimation and alert decisions are inherited. Only active 48-board intervals change.

Use A, B, L, H, s and r from within48. Let F be the absolute lower margin before the sides48 multiplier, available as `tailfit48_lower_floor_pp` on the eligible path and zero when ineligible. For each side multiply the 32 clipped terms in `basis` by its coefficient vector and sum. The first 24 are inherited, the last eight summarize measured position effects, noise and shape. Clip each sum to [−0.16, 0.25] to obtain d and h.

- For risk below 0.02 use L′ = L + (d + 0.005) max(0.10, A) and H′ = H + h max(0.10, B).
- Otherwise use L′ = L + 0.017 and H′ = H − 0.030. The 0.50 alarm threshold remains separate.
- The lower margin is max(0.57 F, s max(0.15, L′ − r)). The upper margin is s max(0.10, H′ + r). Clip the endpoints to [0, 100]. The per-draw 0.57 F term is an absolute margin in percentage points. F is already zero outside its original eligibility rule.

Training uses the first 5,000 stream 12 draws in every paid 48-board cell. The loss uses logistic approximations to each tail rate in percentage points. Write D = lower − upper, T = lower + upper − 1.15 and [x]₊ = max(x, 0). Average T² + 3D² + 8[T − 0.95]₊² + 15[|D| − 0.95]₊² over cells. Add 60 times the sum of squared mean T and squared (mean D + 0.06), 0.55 times the sum of squared weights and 15 times the mean unprotected width change with protected contributions set to zero. The width term uses 256 draws per cell. The clipped logistic calculation, active rows and initial protected offsets are specified in `optimize`. The two final protected offsets and the 0.005 intercept change were selected during development. All windows were used, including those outside the earlier tree fit.

Count a loss below if the old interval covered μ and the new lower endpoint is above μ. A recovery reverses that event. The historical decomposition changes unprotected and protected equations at 0.75 F in sequence, then changes the multiplier to 0.57 and zero. Holding board IDs and weights fixed, m − μ = (m₉ − μ) + (m − m₉), where m₉ uses all nine records on each selected board. For each side the paired Monte Carlo variance of the change in a cell's miss fraction is [a + b − (a − b)²/n] / [n(n − 1)], with a new misses and b recoveries. Sum cell variances, take the square root and multiply by 100 divided by the number of cells for the equal-cell standard error in percentage points. This describes assignment variability on fixed data. It does not include new hardware or calibration uncertainty.

## Adapting both margins to observed sparse-sample risk

[Report](docs/en/risk48.md) · [Protocol](validation/RISK48_PLAN.md) · [Coefficients](validation/risk48.json) · [Training code](src/risk48_fit.py)

Apply the rule only on the active 48-board limit48 path. Let L and H be the distances from the estimate to the prior clipped endpoints, F the original eligible lower floor and s the standard error, all in percentage points. A and B are the within48 residual quantiles. The existing risk score p triggers protection at 0.02 and an alert at 0.50. Actual sparse membership enters training and scoring only.

In the [implementation](src/risk48.py), `basis` augments the previous 32 terms with five piecewise linear functions of p and four terms from the prior upper quantile, position effect and two largest measures of full-reading variation. Clip each term to [−2, 2]. Take four dot products, add 0.011, −0.030, −0.006 and −0.072 in lower unprotected, lower protected, upper unprotected and upper protected order, and clip the sums to [−0.27, 0.36]. Call the results d, e, h and j.

- Without protection use u = max(0.1, A)d and v = max(0.1, B)h. With protection use u = 0.32e and v = 1.10j.
- The new lower and upper margins are max(0.57F, 0.08s, L + su) and max(0.06s, H + sv). Clip endpoints to [0, 100]. Positive values of `lower_change_pp` and `upper_change_pp` indicate widening on the corresponding side after clipping.
- The `score_only` control refits the four projections using just the intercept and risk terms. The base interval and adjustment scales retain the original observed features.

The first 5,000 draws per cell and all sparse draws of stream 13 contribute to two losses. Smooth each miss rate with a logistic function. Set D to lower minus upper and T to their sum minus the target in percentage points. With [x]₊ denoting the positive part, average T² + bD² + c[|D| − g]₊² + 5[T − 0.65]₊² across cells. Add m times the sum of squared mean T and squared deviation of mean D from its target. The parameters (sum target, difference target, b, g, c, m) are (1.14, 0.045, 3, 0.80, 10, 80) overall and (0.414, 0.035, 5, 0.26, 18, 36) for the sparse loss. Their weights are 1 and 4. Include mean width changes estimated on every sixteenth training row with weights 16 and 1.6, and squared weight penalties. Run L-BFGS-B for up to 100 iterations, round coefficients to four decimal places and choose the final intercept adjustments during development.

For historical attribution, reduce the within48 upper minimum from 0.25 to 0.10 standard errors and then substitute the unprotected and protected limit48 upper formulas in turn. Contributions depend on this order. With reference μ, full readings on selected boards at unchanged weights m₉ and reported estimate m, decompose μ − m = (μ − m₉) + (m₉ − m). Paired miss-rate changes use the standard errors described in the preceding section.

## Adjusting the lower endpoint for short readings with the upper endpoint fixed

[Report](docs/en/lower48.md) · [Frozen plan](validation/LOWER48_PLAN.md) · [Measured contrasts](src/lower48_features.py) · [Fit](src/lower48_fit.py) · [Weights](validation/lower48.json)

Apply the adjustment only where risk48 adjusted both margins at 48 paid boards. Keep the estimate m, upper endpoint U, protection and alerts. Let L be the distance from m to the previous lower endpoint, s the standard error and F the original floor before multiplying by 0.57. Each is in percentage points.

### Measured contrasts

For group g write Nᵍ, Pᵍ and Qᵍ for the population size, pilot count and number sampled after the pilots. Let N denote the total population size. In groups with at least two fully measured boards let μᵍ and Vᵍ be their sample mean and variance. For each such board compute the population variance of the scores from all 84 triples, then average those variances in the group to get Wᵍ. For a short reading i in that group let yᵢ be its three-pair mean and Rᵢ be 8/9 times its three-pair sample variance.

- Set aᵢ = (Nᵍ − Pᵍ) / (Qᵍ N s) and dᵢ = aᵢ (yᵢ − μᵍ). Return zero contrasts if s is zero. Skip short readings from groups with fewer than two full readings.
- With ε = 10⁻¹² + 0.01 s² use the sum of dᵢ and four sums of dᵢ Z / (Z + c Vᵍ + ε) with Z equal to Wᵍ or Rᵢ and c equal to 1 or 0.05.
- The remaining seven terms are the positive and negative sums of dᵢ, its maximum and minimum including zero, √Σdᵢ², √Σ(aᵢ² Wᵍ) and Σ dᵢ (Rᵢ − Wᵍ) / (Rᵢ + Wᵍ + ε). Round the 12 contrasts to eight decimals.

### Estimation and fitting

The [basis function](src/lower48.py) augments 16 existing terms with 19 terms including these contrasts and interactions. Clip each term to [−2, 2]. Take a dot product with the coefficients for the relevant protection status and clip the result z to [−0.43, 0.60]. Protection starts at a risk score of 0.02 with scale t = 0.36. Otherwise t = 0.60. The alert threshold stays at 0.50.

- The margin is max(0.57 F, 0.08 s, L + s t z). Return [max(0, m − margin), U]. Positive `lower_change_pp` means more room than risk48. Refit `reduced` on the first 16 terms with the same objective.
- Use the first 5,000 draws per stream 14 cell and separately all sparse draws. The two sets overlap. Approximate cell lower miss rates with a logistic function and fix observed upper rates. With rates in percent let T be the lower rate minus its target and D the lower rate minus the upper rate.
- For each set take the mean across cells of T² + 3D² + 15 max(0, |D| − g)² and add 60 × (mean T)². Use (target, g, weight) of (0.495, 0.72, 1) overall and (0.220, 0.26, 4) for sparse. Estimate mean margin changes on every twelfth training row, adding 55 times the overall change and 18 times the sparse change. Penalize the squared coefficient norms by 0.26 for unprotected and 0.22 for protected. Run L-BFGS-B for up to 110 iterations and round coefficients to four decimals.
- For the logistic approximation with reference μ let x = (m − μ − L) / (s t). Use sigmoid((x − z) / 0.029) only for rows with x > −0.61 and m − μ above the minimum margin. Evaluation compares actual endpoints with μ. With the upper endpoint fixed, the net change in lower misses is the negative of the change in hits. Paired standard errors follow the previous method.

## Balancing misses at 48 boards

[Report](docs/en/equal48.md) · [Plan](validation/EQUAL48_PLAN.md) · [Prediction](src/equal48.py) · [Fit](src/equal48_fit.py) · [Frozen coefficients](validation/equal48.json)

On the active 48-board lower48 path, let m be the reported mean, L and H the distances to its two endpoints, s the standard error and F the original lower floor before multiplication by 0.57. Keep the schedule, m, risk score, protection (at least 0.02) and alert (at least 0.50). The 71 terms in `basis` include the previous 35 terms evaluated with the current margins, summaries of measurement noise and variation across sampled devices, and interactions. Standardize L and H by max(s, 10⁻¹⁵) and clip each term to [−2, 2].

For each side and protection state, add the policy intercept to the inner product and clip the result z to [−0.30, 0.42]. For the lower side, t is 0.55 without protection or 0.32 with protection. For the upper side use 0.65 or 1.10. The new distances are max(0.57 F, 0.08 s, L + s t z) below and max(0.06 s, H + s t z) above, each with its own t and z. Clip endpoints to [0, 100]. Positive changes mean more distance from m than lower48. Other paths pass through unchanged.

### Training and calibration

Use the first 5,000 draws in each of 592 paid 48-board cells of stream 15 and a second loss over all 517,746 sparse draws. Let e be m − μ for the lower side and μ − m for the upper, with μ the frame mean. For baseline distance B and x = (e − B) / (s t), approximate a miss by sigmoid((x − z) / 0.025) when x > −0.48 and e exceeds the side's minimum distance. Use zero otherwise. Evaluation counts actual endpoint misses.

- Let a and b be the resulting lower and upper percentages by cell. Put T = a + b − 2r and D = a − b. The loss is the mean of T² + 6D² + 40 max(0, |D| − g)² over nonempty cells plus 90 times the sum of squares of the two means of T and D. Use (r, g, weight) = (0.514, 0.56, 1) overall and (0.215, 0.21, 6) for sparse draws.
- Estimate the two mean width changes before endpoint clipping on every 16th training row. Their weights are 80 and 15. Penalize the sum of squared coefficients with weight 0.72 without protection and 0.52 with protection. Start from zero, run up to 115 L-BFGS-B iterations and round coefficients to four decimals.
- Calibrate with the second block of 5,000 draws per cell and all sparse draws. Sparse observations overlap training and calibration. For each side alternate a protected offset for the sparse target and an unprotected offset for the overall target four times. Split sorted residuals x minus the projection at the requested count, accounting for fixed misses and hits at the clipping limits. Use the midpoint rounded to six decimals. Targets in percent (overall, sparse) are (0.450, 0.184) below and (0.535, 0.190) above for equal48, (0.502, 0.207) and (0.544, 0.204) for compact. These are calibration targets. Rounding, shared draws and new assignments can change observed rates.

A cell's gap is |a − b| using actual percentages. Coverage is 100 − a − b. On the same draws, net new misses are losses minus recoveries. The paired Monte Carlo error follows the preceding experiments. It quantifies variation in the mean change across simulated assignments and does not cover new device populations or the maximum gap.
