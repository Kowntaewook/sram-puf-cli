[Korean edition](../../ko/validation/RADIUS48_PRECISION.md) · [Original](../../../validation/RADIUS48_PRECISION.md) · [Report](../radius48.md)

# Additional Monte Carlo precision check

This is a secondary, post hoc analysis after the first two additional-window runs. Keep the six below-target adjusted limits in the main report. No thresholds or measurement rules change. Do not pool with the earlier simulations.

For legacy51, evaluate all 50 additional combinations, all four targets and both decision and paid views. Enumerate all eligible pilot sets and sample uniformly with replacement conditional on each reachable event. Use exactly 40,000 assignments per event in eight batches of 5,000. Reuse the same assignments for identical decision and paid events. When the target is 0.2, draw the union of the two early events separately for paid count 36. Use seeds [16007001, window index, target index, event index, batch index] starting at zero. Event order is 24, 36, 48, followed by their early union when needed. Score only the frozen radius48 intervals. Use Bonferroni Wilson limits with 1,150 cells across both views jointly. Report all results in a separate table regardless of outcome. These are conditional simulations with no change to operational billing.
