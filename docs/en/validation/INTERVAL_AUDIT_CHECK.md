# Rechecking the selected independent-pair validation method

[Validation plans](README.md) · [Korean edition](../../ko/validation/INTERVAL_AUDIT_CHECK.md) · [Original protocol](../../../validation/INTERVAL_AUDIT_CHECK.md)

In the [planned comparison](INTERVAL_EXTENSION_PLAN.md), the primary candidate `adjusted_288` met the practical criterion in 24/28 conditions and comparator `cf_288` in 28/28. Retain both results. The basic Cornish–Fisher approximation with 288 pairs was selected retrospectively on those data. Recheck it under separate assignments.

- Run 200,000 trials each at 20270511 and 20270521. Compare basic t, `cf` and `adjusted` on identical sets of 288 pairs. As before, initialize the PCG64 validation stream with `[evaluation seed, 9173, panel index]`. Separately use `[evaluation seed, 8191, panel index]` for board order without replacement and round permutations to determine stops at 24 and 36 boards. These are reassignments of the same finite panels from existing families.
- Validation samples are independent of stopping and identical across the four targets. Report overall passes across seven panels. Report early and size-specific stops separately for observed conditions. The primary criterion is that each panel's 95% Wilson interval pooled over the two assignments lies inside 94.5–95.5%. Keep interval widths and methods fixed during validation.
- For the separate rare-stop experiment at STM32 target 0.2, generate additional validation samples matching the observed counts at 24 and 36 boards. Use 20270531 for independent validation with the actual rare-stop denominators fixed. Do not compute paired differences with the original estimates or pool with the ordinary evaluation.
