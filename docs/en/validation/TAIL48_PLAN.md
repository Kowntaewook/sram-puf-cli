# Stopping count and tail calibration for XMC

[Validation plans](README.md) · [Korean edition](../../ko/validation/TAIL48_PLAN.md) · [Original protocol](../../../validation/TAIL48_PLAN.md)

Freeze [the new calculation](../../../src/tail48_method.py) before the new randomizations. From 2127f8e select the 17 pooled exact stops with larger absolute bias for weighted than balanced in [the primary table](../../../results/center48/xmc.csv) and the 10 pooled overall weighted failures in [the additional windows](../../../results/center48/extra.csv). Keep the other 55 exact stops and 46 additional cells visible. Never reselect using the new draws.

Compare balanced, weighted, the inner change alone, the tail change alone and their combination (adjusted, primary) on identical inputs. Measure absolute mean signed error within each cell, then average equally. Seek a reduction versus weighted on the 17 and across all 72 exact stops, recovery of the 10 coverage failures and retention of all prior passes. Report regressions, RMSE and paired Monte Carlo errors separately. Use simultaneous approximate intervals for the two signed biases in each of the 72 cells to bound the absolute gains conservatively, including sign changes.

Retain [the earlier decision rule](CENTER48_PLAN.md). XMC2016 and XMC2015 blocks 04, 08, 11 use 1,200,000 draws per year and seed (20290111 and 20290121, batches 0–5). Score overall, early and by stop. Replace only the six target 0.5 pp, stop 48 decisions with 90,000 accepted draws per seed (20290131 and 20290141 with year streams). Show ordinary results too. Separately run blocks 02, 03, 05, 06, 07, 09, 10 overall using 1,200,000 draws per seed (batches 6–11). Require each pooled 95% Wilson interval entirely inside 94.5–95.5%. Count invalid intervals as misses.

Retain the original point estimate, stop, prefix, 160 draws, interval width and 48-board cap. Compare acquisition costs to fixed46 on the first 1,250 allocations per primary batch. Coefficients were chosen after exploration on these same boards and windows. The replay measures randomization stability on known finite populations. It cannot establish coverage on unseen devices.
