# Ablation of the observed range constraint

[Plans](README.md) · [Korean](../../ko/validation/SHIFT48_ABLATION.md) · [Original plan](../../../validation/SHIFT48_ABLATION.md)

In the [follow-up](SHIFT48_FOLLOWUP.md), both fitted estimators missed 295 of 6,000 cases in the later upper20 window at target 0.2 and stop 36. The second stream had 94.77% coverage. In the first stream all 138 tilt misses resulted from restricting the point to the observed maximum. A rare low-variance sample can omit parts of the target population.

Preserve the preceding tables. Use the [same two fitted regressions](../../../src/shift48_external.py) without refitting. The versions ending in _free allow extrapolation outside the observed sample range, bounded only to 0–100%. This is appropriate to study only within the calibration domain. Keep the sampling plan and interval width. Use tilt_free as the primary follow-up and mix_free for comparison.

Repeat all eight scenarios using independent streams based on 20302611 and 20302621 plus 20 times the composition index. Retain the same sample counts, comparisons to partial, 48-device ceiling and 95% pooled coverage criterion per stop cell. Also report stream minima and the 24-cell adjusted lower limits. These are exploratory repeat tests on known compositions.
