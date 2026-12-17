# Additional precision check for XMC stops at 36 boards

[Validation plans](README.md) · [Korean edition](../../ko/validation/CONDITIONAL48_CHECK.md) · [Original protocol](../../../validation/CONDITIONAL48_CHECK.md)

In the [initial analysis](CONDITIONAL48_PLAN.md), 28,969 XMC2016 paths stopped at 36 boards with a target of 0.2 percentage points (pp). Coverage was 94.7565%. The Wilson lower bound of 94.4938% fell just below the prespecified 94.5% threshold. Retain this result and collect more samples without changing candidates or decision criteria.

- Use two sequences of 20 consecutive seeds starting at 2027101100 and 2027102100 on XMC2016. Generate 100,000 new assignments per seed. Keep them separate from the original 600,000 trials.
- Freeze the same-panel calibration table. Compute coverage and mean width for early stops combined and for stops at 24 and 36 boards separately at targets of 0.4, 0.3 and 0.2 pp. Compare with 46 boards × 7 positions on the same assignments. Exclude 48-board paths because their calibration is unchanged.
- The primary condition is the borderline 36-board stop at 0.2 pp. This check addresses only precision under reassignment within the panel. Preserve the initial decision, the failure of temporal transfer and the distinction between regular and conditional samples.
