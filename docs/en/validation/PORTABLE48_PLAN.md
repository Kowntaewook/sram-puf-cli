# Locked evaluation of intervals without a target calibration table

[Validation plans](README.md) · [Korean edition](../../ko/validation/PORTABLE48_PLAN.md) · [Original protocol](../../../validation/PORTABLE48_PLAN.md)

## Design and endpoints

Keep the original balanced assignments, stopping rule, point estimates and earlier methods. The estimand is the average of the 36 pair mismatch percentages across every board in a fixed nine-position frame. The audit supplies a separate interval. Report the full width and audit RMSE as well as coverage. No target-panel table, mean, label-based adjustment, or tuning on evaluation outcomes may enter a proposed interval. Reconstruct the historical 8-pair transfer separately using its original seeds.

A cell passes if its two-sided 95% Wilson interval for Monte Carlo coverage lies within [94.5%, 95.5%]. Count invalid intervals as misses. Report all paths and early paths (stops at 24 or 36) separately, plus individual stops as diagnostics. A missing early event is unassessed. Use a separate conditional replay for the rare STM32 early cell at 0.2 pp. These are per-cell checks. They do not imply simultaneous confidence or distribution-free validity.

## Frames of at least 48 boards

The source screen uses only XMC2015 observations, 300,000 draws, seed 20271102, and the common XMC billing model. Screen 5 prefix sizes × 7 bit budgets on overall coverage and four early subsets. Of 24 eligible designs, the primary economy rule uses the lowest mean incremental charge across targets, breaking ties by width. Freeze **24 boards × 48 random bit comparisons per board**. For each board sample (position pair, bit index) uniformly with replacement, independently of the assignment. Reserve all nine reads. Use the existing finite-population and moment correction with estimated within-board variance. For historical aggregates simulate the exact conditional binomial counts. Randomization adds uncertainty and shares boards with the stop.

Freeze two alternative screen winners, maximum Wilson slack (40 × 48) and minimum width (48 × 96). Include a zero-additional-read variant (reuse) with the same 24 × 48 draws restricted to the three assigned positions. This approximation uses the same interval calculation despite the dependent assignment. Also compare full scores at 24 × 9, fixed 46 × 7 and 40 × 8, independent 8 pairs, and existing STM32 imputation where available. Price the union with the original plan, first 5,000 assignments per seed and reported stratum at most. The hard limit is 48 distinct boards. Cost comparisons across passing options are descriptive.

Use 300,000 draws each for seeds 20271211 and 20271221, on XMC2016, STM32 and the five TalTech configurations at 0.5, 0.4, 0.3 and 0.2 pp. Reuse random assignments across targets. Rare replay uses eight streams of 10 million attempts per seed starting at 100 times the seed. The seven frames are known from earlier work. Some XMC boards recur across years and TalTech configurations share chips.

## Independent small frames

Before scoring, freeze the two room-temperature folders of [the UNO archive](https://github.com/SEAL-IIT-KGP/The-SRAM-PUF-Calibration-Chronicles/tree/b67b770c1f883f8cc6dce41206c859db0cc15307), SHA-256 `20178610ee0451a7a9f62f28b15e0492c8be35e769d7cc4bbc04398491e03916`. Treat 10 and 8 boards as separate frames of one new hardware family. Use ordinal repeats 2–10 after sorting by measurement number, matching addresses within boards. Use every board and independently draw **four full pair scores per board with replacement**. This gives at least 24 within-board residual degrees of freedom. Use a stratified t interval. Compare 2, 3, 6, 8, 12 and 24 draws per board and 8, 12, 24 and 48 unstratified board-pair draws with replacement. Use the two regular seeds and counts above. Report distinct requested records and physical cycles through the last requested repeat, including skipped positions, relative to full enumeration. No monetary assumptions. This tests the same estimand on new hardware at small N. It cannot evaluate the 24/36/48 stopping rule.
