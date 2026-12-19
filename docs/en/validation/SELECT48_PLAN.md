# Comparing correction policies and 35 losses

[Plans](README.md) · [Korean](../../ko/validation/SELECT48_PLAN.md) · [Original plan](../../../validation/SELECT48_PLAN.md)

Baseline d961927. Fix the 35 pooled losses and 207 gains against taper from the 456 established external cells. Keep the original subset of 408 separate. Deferral retains the margin interval shift and width but reports the taper point. Compare taper, margin, never applying the last step, deferring at 0.4 and 0.2 with 36 chips as in the earlier sensitivity study, and a binary decision using observations at the stop. Do not select using composition labels, chip identities, window labels or reference means.

Keep all XMC margin estimates and intervals, and repeat XMC with the new seeds in select48_study.py. Preserve the 48-chip limit, original schedule, receipts and width in both studies. Require 95% observed coverage in each pooled exact-stop cell across 2,664 XMC and 504 external cells. Also report separate streams, a one-sided Wilson lower bound adjusted over 3,168 cells, and natural stops.

For external point accuracy compare equal-cell mean absolute bias and mean RMSE against margin on the 35, the previous 408 and 456, and two additional compositions separately. Report losses as well as gains, including former gains. Report paired uncertainty on the same allocations. Keep the original eight development compositions for pilot comparisons, two batches with seeds 20600101 and 20601101 plus frame and stop offsets. Freeze the decision before any new evaluation scores. The previous compositions have informed development and are replays. The two additional compositions use the same recorded chips. Remove 6/11/3 or 7/3/10 from the same three bands as margin using 20609101 and 20609102 on the first window, retaining the same devices for both windows.

Generate unscored conditional draws in advance. The two streams in select48_design.py use 50,000 ordinary allocations each per composition and window. Only the five rare exact stops use 3,000 independent conditional assignments per stream. Keep the naturally observed stopping counts for ordinary estimates and costs.
