# Independent validation on 154 IoT-LAB M3 boards

[Korean edition](../../ko/validation/M3_48_PLAN.md) · [Original plan](../../../validation/M3_48_PLAN.md) · [Manifest](../../../validation/m3_154.csv) · [Results](../m3_48.md)

Freeze the external estimators at 2e08b75. Use all 154 STM32F103REY boards in the Lanzieri release. Check published sizes, MD5s and identifier consistency and distinctness. Sort by numeric log timestamp and suffix and take ranks 2–10 and 11–19.

Retain the four targets of 0.2, 0.3, 0.4 and 0.5 pp, the 24, 36 and 48 board stops, and reservations of 36, 30, 24 and 24 boards. Draw two streams of 50,000 ordinary assignments per frame. For existing rare or undersampled pairs, allow one million separate proposals per frame and stream to collect 3,000 trials per pair. Exclude them from natural and cost aggregates. Conditional stream ranges were separated before scoring.

Compare balanced with robust on mean absolute bias, RMSE and width across two windows and four targets. Check observed coverage against 95% and report adjusted one-sided Wilson bounds separately for the 24 stop cells. No credit for missing or undersampled cells. Include stopping observations in the fixed46 resource comparison.
