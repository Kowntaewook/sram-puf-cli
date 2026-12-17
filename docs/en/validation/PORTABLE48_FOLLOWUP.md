# Follow-up after observing the locked results

[Validation plans](README.md) · [Korean edition](../../ko/validation/PORTABLE48_FOLLOWUP.md) · [Original protocol](../../../validation/PORTABLE48_FOLLOWUP.md)

This is an exploratory revision. Development included the original seven frames and the first UNO outcomes. Fresh simulation seeds test replay stability on the same boards. The number of boards and the acquisition schedule can be proxies for hardware family. An unseen large frame is still required.

Keep the first endpoints and accounting definitions. Test the rules in `src/portable48_rules.py` against the earlier controls on paired assignments, 300,000 trials each at 20280111 and 20280121. Use the existing rare replay at 8 × 10 million attempts per seed. Include raw stop strata. Use confidence bounds without rounding. There is no selection on the new seeds.

* For a prepaid 84-board frame with the original nine-day calendar, reuse the earlier day-eight imputation. No extra charge.
* Where the cap covers at least half of a frame of 48 or more, try Student intervals with a fresh six-position subset per board on the first 24 slots. Compare a cheaper five-position subset. Account for within-board sampling with the existing pair overlap coefficients.
* For larger frames, use a fixed prefix of 36 boards and 32 bit comparisons each, recording all nine positions. Compare 24 × 25, 30 × 32 and 48 × 48. Earlier pilots on the XMC frames explored 12–96 bits per board and fixed or stop-dependent prefixes. The same boards informed the revision. Charge the longest required sequence for every board. Report the lowest observed additional charge that passes both overall and early checks as descriptive only.
* For small UNO frames, keep four independent pairs per board. Sample 128 independent bit indices with replacement within each request. Compare two, three and six requests and the previous four full scores. Pilots explored 64–512 bits. Bit sampling adds variance and changes no acquisition cost when the pairs match. Report width, RMSE and distinct records.

Also check two untouched environmental sweeps in the pinned UNO archive. Sort the available levels per board and select nine ranks round-half-up at equal spacing from minimum to maximum. Score against each sweep's own mean over all 36 pairs. These observations reuse boards and change the estimand from repeated room measurements to comparisons across levels. Count distinct records only for sweeps. No cost in currency or acquisition time is available for changing levels.

The earlier method's live constant-count check now uses integer extrema to match the simulation on repeated non-exact fractions. Its validated arithmetic is shared with the new prefix methods. No original trial had a zero-width interval.
