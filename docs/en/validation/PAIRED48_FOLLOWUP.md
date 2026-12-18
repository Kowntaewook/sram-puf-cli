# XMC follow-up for the transfer trade-off

[Validation plans](README.md) · [Korean edition](../../ko/validation/PAIRED48_FOLLOWUP.md) · [Original protocol](../../../validation/PAIRED48_FOLLOWUP.md)

[The first locked study](PAIRED48_PLAN.md) improved both errors on the previous 28 transfer cells. In the other 148 it introduced 28 joint losses against fold_buffered. The number of cells reaching 99% coverage rose from 154 to 158. Keep these findings and check a more conservative change to the center.

[Blend](../../../src/paired48_blend.py) 25% of fold_buffered and 75% of paired_transfer with no condition-specific exception. For each training year, use the 96th percentile of absolute development errors after subtracting the profile allowance with third moment coefficient 0.23. Multiply by the square root of the reserved board count divided by 24. Take the maximum across 88 training cells, scale back by the square root of 24 divided by the reserved board count and round upward to 0.005 pp. The first study and both historical panels informed this choice.

Freeze the [replay](../../../src/paired48_followup.py) before new assignments. Compare all three centers with their own widths on two new streams 20300311 and 20300321 and conditional streams 20300331 and 20300341. Use the same batch sizes, exact-stop substitution, costs and 176-cell observed coverage and lower-bound checks as the first study. Keep the original 28 and report the newly worse 28 separately. Seek lower equal-cell mean absolute bias, RMSE, width and excess coverage than fold_buffered and fewer joint losses and 99% coverage cells than the first candidate. Report the trade-offs regardless of outcome. This follow-up applies only to year exclusion.
