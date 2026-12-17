# Additional precision check for STM32 stopping at 48 boards at 0.4 pp

[Validation plans](README.md) · [Korean edition](../../ko/validation/INTERVAL_RARE_CHECK.md) · [Original protocol](../../../validation/INTERVAL_RARE_CHECK.md)

The two assignments in the [original evaluation plan](INTERVAL_EXTENSION_PLAN.md) produced 10,162 cases. Directional intervals covered 9,648, giving a Wilson lower bound of 94.4986%. Retain this failure against the 94.5% threshold.

To distinguish limited precision from calibration failure, freeze one additional experiment with the same table and algorithm. Restrict to paths reaching 48 boards at target 0.4 percentage points (pp). Keep the original two assignments separate. Allocate 1.28 billion candidates across 16 streams of 80 million each starting at seed 2027050100. Apply the same Wilson criterion. With about 40,000 observed stops, standard error near 95% is roughly 0.11 pp.

This additional reassignment was designed after inspecting the earlier results. It leaves them intact, reuses the same chips and does not retrain condition-specific calibration tables.
