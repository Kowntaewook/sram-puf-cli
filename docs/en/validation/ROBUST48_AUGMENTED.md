# Calibration with simulated removals

[Korean edition](../../ko/validation/ROBUST48_AUGMENTED.md) · [Original protocol](../../../validation/ROBUST48_AUGMENTED.md) · [Results](../robust48.md)

Generate 50 training masks, independent of the assignment streams. Use shared coefficients for common stops and fixed shifts for rare stops. Re-estimate all 44 shape coefficients for each set of underlying slopes. Compare natural, guard and the first candidate on matched draws. The design uses previously seen chip records.
