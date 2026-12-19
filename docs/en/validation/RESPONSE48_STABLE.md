# Protect earlier composition gains

[Plans](README.md) · [Korean](../../ko/validation/RESPONSE48_STABLE.md) · [Original plan](../../../validation/RESPONSE48_STABLE.md)

The [first replay](../../../results/response48/aggregate.csv) after 32a6408 improved both errors in 19 of 19 historical losses versus tilt_free, but 40 of 192 known stop cells regressed jointly, including 35 of 111 historical gains. Both averages rose for thin_low. Retain those results. Pilot calculations suggest restricting response to early stops at targets 0.2 and 0.3 will worsen thin_low. Include this early_only control.

Freeze [stable](../../../src/response48_external.py), [its fit](../../../src/response48_pilot.py) and [replay](../../../src/response48_mixture.py). Add a regularized residual to tilt_free with the same 126 terms. The eight original pilot mixtures inform the fit, with penalties for regressions by mixture, stop and on the 111 prior gains. Report both methods, both historical baselines, the controls, and losses. Use tilt_free as primary. Preserve measurement and width. The first three withheld scenarios have now been inspected.

Follow the [external plan](RESPONSE48_EXTERNAL.md) on new streams 20303411 and 20303421 plus 20 times the composition index. Keep the 192 known and 72 previously withheld cells separate. Also hold out two further 325-chip compositions with 48 stop cells. Remove ten scores below 1% and ten from [1%,3%), then 15 from [1%,3%) and five from [6%,9%) with seeds 20303323 and 20303324. Match IDs across windows using the first window. Require 95% observed coverage per exact pooled stop and at most 48 chips. These are new allocations on known chips.
