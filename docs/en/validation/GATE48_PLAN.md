[Korean edition](../../ko/validation/GATE48_PLAN.md) · [Original](../../../validation/GATE48_PLAN.md) · [Report](../gate48.md)

# Choosing the alert by the measured count

Freeze this protocol and its implementations against bcaebe0 before the full run. Streams 0–5 are development data. The aggregate balance of recovered and lost intervals on stream 5 determines the enable list. We explored changes in margin length using the same 25 mixed windows and old conditional draws described in UPPER48_PLAN.md. A batch smoke check on one large and one small job prints only sizes and the first historical row. No selection by stream 6 results.

## Intervention

Keep the prior scheduler, 48-board cap, groups, pilot decision, full-reading reservations, point estimate and fallback. For eligible draws, record the original upper48 signal. Apply it at paid counts 24, 30 and 36 where recovered intervals outnumbered losses. At 48 use the no-alert limits. Keep all originally flagged draws outside further compression, including those suppressed at 48. On eligible quiet draws with standardized median below 0.1, cut the visible upper margin by 18.75%. Otherwise cut the lower margin by 5% and, up to 30 boards, the upper margin by 10%. Use no reference labels, unseen measurements or source identity at prediction time.

## Endpoints and checks

- Replay all earlier streams with their original families. Recheck the two early events, previous six rows and 2,240 wider rows. Break down the 6,984 losses and 2,508 rescues compared with no_alert by side and top-count evidence. For mixed paid events only, distinguish raw and applied flags, include suppressed cases in recall, and leave precision undefined for zero alerts. Use the same post-prediction top 5% label and tie rule as upper48.
- Freeze stream 6 at 54007001 plus the existing source and window offsets. Check for seed overlap. Repeat the full stream 5 protocol with 20,000 ordinary draws for each natural stopping and cost row and 40,000 draws per reachable conditional event. Reuse identical event draws, sampling the paid 36 union at 0.2 separately. Apply the prior joint one-sided Bonferroni Wilson correction per source and method across planned windows and both conditional views, with a separate natural family.
- Require at least 95% observed coverage in every reachable decision and paid cell. Report adjusted lower misses, natural coverage, changed widths and all tradeoffs. Require identical point errors and costs and lower mean width and excess over 95% in mixed paid cells, weighting cells equally. Compare upper48, no_alert, gate_only, cuts_only and gate48 on the same mixed assignments of streams 5 and 6. Keep small censuses and single-group results separate. This checks randomization on reused finite frames. It cannot establish transfer to new hardware.
