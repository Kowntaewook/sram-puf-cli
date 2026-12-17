# Does adjusting the correction after a 24-board stop reduce the remaining losses?

[Experiment reports](README.md) · [Korean edition](../ko/refine.md)

**Among 340 baseline conditions, RMSE losses fell from 18 to 1 and target exceedance-rate losses from 5 to 0** against [the existing `transfer` correction](transfer.md). Of the 18 RMSE losses, five became wins and 12 ties. Three of the five rate losses became wins and two ties.

**In separate RF validation, m2_a had 208 fewer exceedances in 5.2 million trials than the previous method.** Against [`damping`](damping.md), the comparator for the original ten extra cases, the same new seed turned nine extra exceedances into 199 fewer. Exceptions by target appear below.

[Validation plan](validation/REFINE_PLAN.md) · [Causes](../../results/refine/focus.csv) · [Branch contributions](../../results/refine/causes.csv) · [Means and outcomes](../../results/refine/summary.csv) · [Loss transitions](../../results/refine/changes.csv) · [Block uncertainty](../../results/refine/uncertainty.csv)

## What happened in the 18 and five losses?

We fixed panel, reference reads, transformation and target from the [previous table](../../results/selector/main.csv). Two XMC2016 conditions overlapped, leaving 21. The main cause in the first table is the final branch with the largest cumulative squared-error increase. We summed paired `selector` minus `transfer` squared errors by branch and divided by all trials in the condition.

| Main source of RMSE loss | Conditions | After adjustment |
|---|---|---|
| High dispersion `wide`, 7 | XMC2016 at 0.5× and 0.75× SD and upper expansion of chip means | 7 ties |
| Concentration at both ends `peaks`, 5 | 4 P6 lighter tails and 1 RF m4_a at 0.5× SD | 5 ties |
| Dispersion adjustment `damp`, 6 | 4 RF m4_a lower expansion, 1 XMC2016 lighter tails and 1 STM32 upper expansion | 5 wins, 1 remaining loss |

- In 13 of 18 conditions the estimates differed in at most four trials each. **The sole remaining loss was STM32 upper expansion at target 0.2 percentage points (pp)**. Only one estimate in 10,000 differed. The stopping standard error was close to target, so further adjustment was withheld. RMSE exceeded `transfer` by about 0.000000053 pp.
- Rate losses comprised three XMC2016 lighter-tail conditions and one each at 0.5× SD for XMC2016 and STM32. For lighter tails, lowering estimates through dispersion adjustment caused only underestimation among new exceedances. At 0.4 pp there were 81 new and 39 resolved cases in 50,000 trials. Both 0.5× SD losses differed by one case each.
- For XMC2016 lighter tails at 0.4 pp, exceedance rates were 10.948% for `transfer`, 11.032% for the [previous `selector`](selector.md) and 10.252% for `refine`. The new baseline run gave 11.275%, 11.370% and 10.615% respectively.

## Why did m2_a gain ten exceedances?

In the [previous RF replay](../../results/refine/rfaudit.csv), each of 52 conditions had 100,000 trials. Against `damping`, `selector` introduced 39 exceedances and resolved 29. The net increase of ten had a Monte Carlo standard error of 9.23 cases. Gains elsewhere partly offset losses at higher SD.

| m2_a set | Previous draws, selector → refine | New draws, selector → refine |
|---|---:|---:|
| 1.5× SD, 4 targets | +14 → −26 | +21 → −5 |
| 2× SD, 4 targets | +11 → −80 | +4 → −99 |
| Other 44 | −15 → −82 | −16 → −95 |
| **All 52** | **+10 → −188** | **+9 → −199** |

Each cell shows net exceedances against `damping` at the same seed. Negative values mean fewer exceedances.

1. At 1.5× SD all differences came from `outward` reverting the center recomputation. Underestimation caused 16 of 17 new cases, and three cases resolved. Increasing a positive correction subtracts more from the mean and may lower an already low estimate.
2. At 2× SD, `outward` added four and `outer` added eight by reverting when the four points at either end had strong influence. The narrow-center branch `narrow` saved one. Overestimation caused seven of eight new `outer` cases.
3. Across the eight original high-dispersion conditions, exceedances fell by 131 against `selector`. Two trimmed-mean paths saved 40 and 115, while round rank and tail checks added 11 and 13. The eight `outer` cases remained. The eight new high-dispersion conditions also saved 129, with mixed target-level outcomes.

## How does the adjustment work?

The [additional adjustment](../../src/refine_adjustment.py) applies only at 24-board stops with a nine-read reference, recorded assignments and different candidate corrections. Stopping size and cost stay fixed. Let D be the selected correction, S the standard error and G the full sample mean minus the trimmed mean of 16 scores after dropping four per side. Scores use pp. Subtract revised D from the sample mean for the final estimate.

- **Round rank.** Compare the eight boards assigned the actual first round against the other 16 across 128 pairs. Average scores of 1 for a higher first-group value, 0.5 for ties and 0 otherwise. Compute directly even if previous code supplied no rank. In `damp` at rank probability ≥0.85 subtract S/4 from D to raise the estimate.
- **Trimmed mean.** Use only when S is below 70% of target. In `damp` below the rank threshold add 0.08 × (G − S/8) to D. In final `recenter` with the span of ordered scores 3–22 above 60% of full range, add 0.10 × (G − S/4) to D. Recheck for each target even if the same 24 boards stop.
- **High dispersion.** When `selector` retains `damping` and first-round rank probability is below 0.85, revert to `transfer` if G exceeds S. Also revert when IQR is below 20% of full range and `damping` increased the correction.
- **Concentration at both ends.** When the span of scores 3–22 reaches 98.5% of full range, move 20% toward the midpoint of minimum and maximum. With weaker concentration and observed IQR below XMC2015 IQR, retain `transfer`. Keep the previous selection if an adjusted estimate leaves the observed range.

## Did previous gains hold?

Arrows show `selector → refine` on matching assignments. Means weight conditions equally. Loss counts indicate higher values than `transfer`.

| Experiment | Mean RMSE (pp) | Mean exceedance rate | RMSE losses | Rate losses |
|---|---:|---:|---:|---:|
| [Baseline 340](../../results/refine/main.csv) | 0.09827510 → 0.09803563 | 2.575647% → 2.565753% | 18 → 1 | 5 → 0 |
| [New baseline 340](../../results/refine/fresh.csv) | 0.09833809 → 0.09810261 | 2.586132% → 2.575794% | 24 → 9 | 7 → 1 |
| [New RF 208](../../results/refine/rfcheck.csv) | 0.08065070 → 0.08054333 | 0.750212% → 0.746837% | 20 → 4 | 3 → 3 |
| [New asymmetric 156](../../results/refine/skew.csv) | 0.10367999 → 0.10362061 | 3.128654% → 3.126795% | 19 → 14 | 5 → 6 |
| [New P6 52](../../results/refine/p6check.csv) | 0.04864112 → 0.04849160 | 0.078058% → 0.078054% | 8 → 0 | 0 → 1 |

- Both sets of 340 retained RMSE superiority over [midpoint](guard.md) throughout. Rate losses against midpoint stayed at three and nine respectively. Baseline `focus29` and `union29` had no losses on either metric against midpoint. Baseline asymmetric 156 retained 0/4 losses.
- Baseline RF losses against `transfer` across 208 fell from 5/0 to 0/0. Baseline losses across 340 against [early](early.md) fell from 5/5 to 5/4. Among the new 292 excluding XMC2016, mean RMSE fell from 0.08974447 to 0.08954542 pp and the rate from 1.959332% to 1.955223%.
- The new 340 introduced no additional losses against `transfer`. Against `selector` directly, both metrics improved in 69 conditions and worsened in 11. RMSE rose in 34 and rate in 16. Mean RMSE for the new `union29` rose from 0.13447600 to 0.13461288 pp.
- Both means fell in all four new RF configurations. Net exceedance reductions from the previous method were 208 for m2_a, 157 for m2_b, 80 for m4_a and 257 for m4_b. Two of three rate losses against `transfer` were new, each by one case in 100,000 for lighter tails at 0.3 pp.
- For P6 at doubled SD and target 0.2 pp, 500,000 new trials gave RMSE 0.09474674 → 0.09470322 pp and exceedance rate 3.3890% → 3.3852% against the previous method. At 1.5× SD and 0.2 pp there were two more exceedances than `transfer`. The mean rate difference across 52 new P6 conditions is very small.

## Validation scope

We froze the rule at [1edc222](https://github.com/Kowntaewook/sram-puf-cli/commit/1edc2226c61f145cdbe76ef159b78ed8c92d91ca) after exploring candidates on `main`, `stress`, `p6` and `rfaudit`. Coefficients stayed fixed. Stop counts and five comparator outputs matched within 10⁻¹² for 1,512 previous condition–seed combinations. Including 788 new combinations, we scored 94.52 million trials.

- New baseline 372 (including 32 originals) and asymmetric 156 used seeds 20270113 and 20270114 with 20,000 trials per condition. RF 208 used 20270115 with 100,000 each. P6 52 used 20270116 with 100,000 each, increased to 500,000 at doubled SD.
- A 20-block jackknife omitted common trial indices across all conditions to estimate standard errors of mean differences. For the new 340, differences from the previous method were −0.00023549 ± 0.00000364 pp in mean RMSE and −0.010338 ± 0.000360 pp in rate. The new RF m2_a count difference was −208 ± 21.05. Here ± denotes Monte Carlo standard error.
- Targets share assignments and RF configurations share chips. This estimates **variation on reassignment of the same chips**. Effects on other manufacturing lots or new chips remain unverified.

## One million additional trials per condition with mixed results

We selected ten remaining losses against `transfer` from the new 340 plus eight high-dispersion RF m2_a conditions. Each used 100,000 trials per seed from 20270117 through 20270126 for 18 million additional trials. We pooled squared errors before taking RMSE, retained the rules and separated [post hoc results](../../results/refine/pooled.csv) from primary validation.

- In the new 100,000 RF trials, m2_a at 1.5× SD and 0.2 pp added six exceedances against `selector`. In the extra million, RMSE fell from 0.11387929 to 0.11385138 pp and rate from 7.8101% to 7.8013%, saving 88 cases. Against `damping` the count fell by 37 and RMSE rose by 0.00000171 pp. Both latter changes were below two corresponding Monte Carlo standard errors.
- Both metrics fell against `selector` in all eight high-dispersion m2_a conditions. Exceedances summed over targets fell by 1,512. The only remaining original loss among the 18, STM32 upper expansion at 0.2 pp, no longer reproduced an RMSE loss against `transfer`.
- For STM32 upper expansion of **chip means** at 0.3 pp there were 55 more exceedances than `transfer` (standard error 18.0). RMSE losses persisted for XMC2016 at 0.75× SD and 0.4 and 0.5 pp, and for all four P6 targets under upper expansion of chip means. Simultaneous gains on both metrics were not universal.

## CLI reproduction

```sh
python3 src/refine.py --view focus
python3 src/refine.py --sample rfaudit --view focus
python3 src/refine.py --sample rfcheck --view m2-high
python3 src/refine.py --sample rfcheck --view uncertainty --against damping
python3 src/refine.py --sample fresh --view changes --against transfer
python3 src/refine.py --sample fresh --view losses --against selector --format csv
python3 src/refine.py --view pooled --target-rmse 0.2
python3 src/refine.py --scores examples/refine_scores.json --reference 9 --order 1 2 3 4 5 6 7 8 9 --target-rmse 0.4
```

The last command uses 24 synthetic scores. Standard error is 0.212532 pp and correction changes from −0.0147500 to −0.0137087 pp. At target 0.3 pp it stops at the same size and withholds additional adjustment. For real inputs use the order recorded when repeating balanced 12-board assignments. Omit `--order` if unavailable.

- In `--view causes`, `branch` is the final `damping` branch, `selection` the `selector` reason and `reason` the current adjustment. `created_low/high` and `saved` count exceedances from comparator to previous selection. `new` and `removed` cover previous selection to additional adjustment. `--view focus` aggregates the main cause by final branch for the baseline 21 and by selection reason for m2_a.
- Positive `*_gain_pp2` and `*_gain_pp` values in the condition table indicate improvement. Differences in uncertainty and post hoc tables are candidate minus baseline, so negative indicates improvement. Count only absolute errors strictly above target.
- For full replay run `python3 src/refine_study.py` then `python3 src/refine_followup.py` for post hoc analysis. Check saved results and CLI with `python3 -m unittest discover -s tests -p 'test_refine.py'`.
