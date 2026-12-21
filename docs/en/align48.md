# Estimating the mean at each stop and across all assignments

[Korean edition](../ko/align48.md) · [Plan](validation/ALIGN48_PLAN.md) · [Earlier study](selective48.md) · [Tables](../../results/align48/) · [Method](../../METHODS.md)

**At unchanged cost and interval width, align48 reduced average absolute bias and RMSE in both new replays.** The gain comes from two simulated low-dispersion cases at a 0.2 pp target. These are two windows on the same 345 AuthentiMem boards. Fitting used historical assignments of both windows. This is a test on new assignments of known devices.

## Where the two earlier losses came from

- Natural bias is the average signed error before taking its absolute value. In the later window the contribution at 24 was −0.001867 pp. The [earlier adjustment at 36](../../results/selective48/marginal.csv) changed its contribution from +0.000919 to −0.000067 pp. An improvement at 36 removed the earlier cancellation. Natural absolute bias rose from 0.000948 to 0.001934 pp in this case.
- When scores fell by 0.2 pp, the absolute-level terms in balanced moved its signed error from −0.010218 to +0.292504 pp. In [the reproduced failure](../../results/align48/diagnosis.csv) the covariance term between the reweighted error and the blended adjustment changed sign. Against drift48, selective48 reduced squared bias by 0.004058 pp² but increased variance by 0.005178 pp². The net MSE increase was 0.001120 pp².

We fit a separate adjustment at each of 24 and 36 using differences between ordered scores and their sample mean. At 36 we also use differences from the assigned triples. The CLI clips the point to the existing interval. A common shift cancels from the active adjustment when routing and clipping stay the same. See [the implementation](../../src/align48.py) for the gates.

## Matched comparison with selective48

Means below weight cells equally within a replay, then average the two new replays. Absolute bias means the magnitude of each cell's mean signed error. All errors and full widths are in percentage points.

| Population | Absolute bias | RMSE | Unchanged width | Mean coverage |
|---|---:|---:|---:|---:|
| 48 natural cases | 0.00020929 → 0.00018456 | 0.051994 → 0.050840 | 0.275161 | 98.458% |
| 55 supported stops | 0.026554 → 0.026386 | 0.064931 → 0.063181 | 0.360067 | 98.583% |
| Two rare stops at 36 | 0.004409 → 0.000367 | 0.039249 → 0.018873 | 0.380464 | 98.025% |

| Stop | Cells | Absolute bias | RMSE | Unchanged width | Lowest coverage |
|---:|---:|---:|---:|---:|---:|
| 24 | 45 | 0.005188 → 0.005162 | 0.049193 → 0.047959 | 0.271213 | 95.845% |
| 36 | 6 | 0.140629 → 0.139281 | 0.156064 → 0.149272 | 0.882526 | 97.900% |
| 48 | 4 | 0.095814 → 0.095814 | 0.105296 → 0.105296 | 0.575990 | 98.915% |

In each replay four stop cells had lower RMSE and 51 were unchanged. In the first replay one of those four had higher absolute bias. This was the early window at 24 (0.000191 → 0.000393 pp). Its natural bias magnitude also rose (0.000199 → 0.000396 pp). In the second replay all four had lower absolute bias. Both replays passed 55/55 at 95% observed coverage. The minimum one-sided Wilson lower bounds adjusted across 55 cells were 95.613% and 95.382%.

Each scenario had 20,000 ordinary draws with four targets. In the first window only 16 and 8 ordinary draws reached 36. The raw coverage counts were **15/16 and 7/8**, both below 95%. In the later window the counts were 330/337 and 284/292. Cells below 3,000 draws stay in [the table](../../results/align48/cells.csv) with supported set to zero. Independent rejection sampling gave 3,000 draws per window and replay for scoring those rare stops. Those draws never enter natural averages.

## Larger comparison at the 0.2 pp target

Each ordinary sample was extended to 200,000 assignments per window per stream, including the initial 20,000. The table pools the two streams before computing errors. The separate 36-board draws are pooled only with each other. This changes how biases average compared with the preceding table.

| Window | Stop | Draws | Absolute bias | RMSE | Coverage |
|---|---|---:|---:|---:|---:|
| 02–10 | Natural | 400,000 | 0.000140 → 0.000012 | 0.078787 → 0.051408 | 97.682% |
| 11–19 | Natural | 400,000 | 0.001208 → 0.000086 | 0.078049 → 0.049142 | 97.780% |
| 02–10 | 24 | 399,775 | 0.000137 → 0.000010 | 0.078804 → 0.051421 | 97.682% |
| 02–10 | 36 | 6,000 | 0.005836 → 0.000155 | 0.040548 → 0.020059 | 98.117% |
| 11–19 | 24 | 393,909 | 0.001182 → 0.000089 | 0.078504 → 0.049466 | 97.778% |
| 11–19 | 36 | 6,000 | 0.002982 → 0.000014 | 0.037966 → 0.017691 | 97.933% |

[Paired comparisons](../../results/align48/pairs.csv) support lower RMSE in six of six and lower absolute bias in four of six. The early window at 24 and under natural stopping has insufficient evidence of a bias reduction. The [control variate diagnostic](../../results/align48/natural.csv) uses the evaluation frame after prediction to check simulation noise. It is excluded from the primary comparison.

## Stress tests and limitations

- Both errors fell in all ten matched shift and reflection cases per replay. The later window at −0.2 pp had RMSE of 0.108516 → 0.019905 and 0.109505 → 0.018972 pp. The [original failure](../../results/align48/transfer.csv) replayed at 0.110713 → 0.019873 pp. The two ±10% spread changes also reduced both natural errors in all four cases per replay. Sparse stops under a scale change have too few observations to support a coverage claim.
- **Leaving a window out of fitting still hurts.** On the second replay, training on the other window alone yielded RMSE of 0.099816 and 0.107376 pp at 36. These models share boards with their evaluation sets. [Window sensitivity](../../results/align48/holdout.csv) limits claims of transfer.
- [First fit](../../results/align48/first/) used a fixed intercept. It fired on 1,778 of 20,000 expanded M3 assignments in the first check and left about 0.047 pp of bias under scale changes. Its evaluation streams became development data. The revision at `6885fce` raised the spread threshold and removed the intercept. Use `--first` to inspect the first fit. Its archived holdout rows report activation and clipping only for the joint fit.
- At this target the 24 and 36 stops both have 36 paid boards and 324 records. All plans stay within 48 with zero added reads. We verified that the historical routing minima and M3 spread bounds rule out any change, then reused the archived 3,552 historical results, M3 estimates and invoices. The M3 plan retains 37.16% fewer modeled starts than fixed46. This does not establish monetary savings at equal accuracy. M3 cannot reach 36 or 48.

## Reproduction

Read the archived results or use the existing live input format offline.

```sh
python3 -BS src/align48.py --phase confirm
python3 -BS src/align48.py --group natural
python3 -BS src/align48.py --view precision --phase pooled
python3 -BS src/align48.py --view natural --phase pooled
python3 -BS src/align48.py --view pairs
python3 -BS src/align48.py --view diagnosis --transform minus0.2
python3 -BS src/align48.py --view transfer --phase confirm --transform minus0.2
python3 -BS src/align48.py --view holdout --phase confirm --stop 36
python3 -BS src/align48.py --first --group natural
python3 -BS src/align48.py --scope external --input examples/center48.json --total 345 --target-rmse 0.5 --stop 24 --format json
```

To rebuild, prepare [M3 archives](m3_48.md) and [AuthentiMem measurements](range48.md) with the research dependencies. The first command regenerates historical coefficients. It is unnecessary for scoring with the frozen coefficients.

```sh
python3 src/align48_fit.py --auth raw/authentimem/data.mat
python3 src/align48_study.py --m3 raw/m3 --auth raw/authentimem/data.mat
python3 -m unittest discover -s tests -p 'test_align48.py'
```
