# Follow-up after the first comparison

The prespecified comparison in 3341504 improved both mean errors over 600 exact stops and in 168 double exclusions. It increased both at 48 and at natural stopping. In the first replay, stops at 48 account for almost all ordinary draws at 0.2 and 0.3 pp. The second rule is exploratory and informed by those outcomes. Retain the first results unchanged.

Freeze pool48_external.guarded before a second replay. Use a weighted average of shrink and pool with a linear adjustment based on taper minus 3.7. At 48 and at 0.5 pp and 36 use 80% pool plus 0.002 minus 0.013 times this difference. At 0.2 pp and 36 add 0.002 to pool. At 0.2 pp and 24 use 25% pool plus 0.005 times the difference. Otherwise use 70% pool at 0.3 pp and 24, and 100% elsewhere, plus 0.012 times the difference. Clip to the same range. Use the corresponding refitted constituent predictions under exclusions. Retain the intervals and cost protocol.

Replay 25 compositions with fresh seeds 20905011 and 20905021 using the same seed offsets. Compare with shrink, pool, select and taper. Repeat the two exclusion tests against matched shrink and select. Report the same primary groups plus natural stopping and the stop-specific regressions. No new XMC result is needed because live XMC is unchanged and has no guard parameters. This checks Monte Carlo reproducibility on known observations.
