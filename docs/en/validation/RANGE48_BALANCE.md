# Reduce the adjustment at late stops

[Korean edition](../../ko/validation/RANGE48_BALANCE.md) · [Original plan](../../../validation/RANGE48_BALANCE.md) · [Results](../range48.md)

Keep the first replay. Equal weighting of stops increased RMSE by 0.191%. Fix the correction fraction at one half, with one third for 0.5 pp at 48 boards. Compare both versions on 23405011 and 23405021. Reuse only the unchanged rare conditional samples. All four added removals have now been seen. Report remaining regressions and the gap to guard.
