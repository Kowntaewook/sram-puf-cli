# Frozen correction decisions from observed scores

[Plans](README.md) · [Korean](../../ko/validation/SELECT48_POLICY.md) · [Original plan](../../../validation/SELECT48_POLICY.md)

Evaluate the fixed file results/select48/parameters.csv with the seeds in SELECT48_PLAN.md. At each target and stop use a linear score with a separate threshold for each direction of the proposed margin change. A nonpositive score defers to the taper point. All such decisions retain the margin offset and half-width. The prior 35 flags inside the eight development compositions were used for pilot fitting. Choices of loss weights and features are exploratory. Both pilot batches informed tuning. The XMC method and invoices are identical to margin by design.

Compare never applying the final correction, deferring at 0.4 and 36 only, deferring in both earlier 36-chip combinations, always applying, and selecting. Also show the old taper, joint, partial and stable controls. For the paired comparisons use taper, the two-stop deferral and margin on every external exact stop. Adjust over three moments for each of 1,512 comparisons. Report ordinary outcomes separately and show application rates and agreement with the better of the two observed outcomes, excluding exact ties. The latter uses the truth after prediction only.
