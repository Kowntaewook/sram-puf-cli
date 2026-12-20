# Independent replay on IoT-LAB M3

The reference is the unchanged external branch of [2e08b75](https://github.com/Kowntaewook/sram-puf-cli/commit/2e08b75c5af745e7a04da59b2438bb2caab98c81). Run range48_follow.predictions with no omission, comparing balanced to its robust control. Include range, natural and guard as secondary references. No calibration, simulated composition changes, selection by outcome, hardware labels in prediction or repeated analysis to choose a winner.

## Independent finite population

Use the [Lanzieri et al. v1 release](https://doi.org/10.6084/m9.figshare.22693495.v1) and [study](https://arxiv.org/pdf/2307.06693#page=4). Fix all 154 STM32F103REY devices in [the manifest](m3_154.csv), in increasing Figshare file ID order. Omit the ten different fmc20 boards and usage metadata. Check published sizes and MD5s locally. Log names, record sizes and headers were inspected for format before registration. No scores or outcomes were computed. Require stable, distinct device identifiers and valid 64 KiB readouts. Do not replace incomplete or duplicate devices. Disclose exceptions before any scoring.

Sort by integer log timestamp then integer record suffix, independent of archive order. Use one-based records 2–10 and 11–19. These are repeated checks on the same hardware. In each frame use all 36 within-chip pair mismatch percentages and the equal-chip population mean for scoring. Cross-check by summing per-bit ones times zeros. Keep raw data, hardware IDs and per-chip responses out of version control.

## Sampling and tests

Use seeds 24005011 and 24005021, five blocks of 10,000 per window and seed, all four targets on the same ordinary assignments. Use residual48_external.draw with seed 100 times the stream seed plus 10 times the zero-based window plus the block index. Keep 48 distinct devices, a shared position permutation, and checkpoints at 24, 36 and 48. Thresholds 0.2, 0.3, 0.4 and 0.5 pp retain reserved sizes 36, 30, 24 and 24. Use only the reserved pair averages and reached triple scores in the predictors.

Report the equal-cell means of absolute signed bias, RMSE, full width and empirical coverage over eight natural-stop cells. Pool simulations before taking absolute values and roots. Show both streams, paired uncertainty and all 24 target by window by stop cells. Use the existing five rare pairs from strata48_replay for separate exact conditional evaluation (3,000 hits per stream) by rejection from independent ordinary draws. For every other stop use its ordinary draws. If fewer than 3,000 trials in either stream, also attempt separate conditional sampling for that pair in both streams. Use seed offsets 50–99 within the same stream and window and blocks of 20,000. Cap at 1,000,000 proposals per stream and window, share proposals across targets and keep the first 3,000 matches. Skip provably unreachable stops. Partial counts are descriptive, never a complete test. Retain ordinary counts and coverage independently. Conditional draws never enter natural outcomes or costs.

Require at least 95% observed coverage in each pooled stop cell. Report the one-sided Wilson lower bound adjusted for all 24 cells as a separate strength-of-evidence check. Mark absent or undersampled cells explicitly. Do not count them as passes or average them into an apparent complete result. Include a complete equal-stop comparison only with all 24 measured. Check the 48-board limit and identical measurement cost against robust. Test decreases in both mean errors and width relative to robust. Report deterioration, ties and all unreachable conditions even if averages improve.

## Resources

Use the original fixed46 comparison on the same ordinary stops. Union the reached triples with seven uniformly chosen positions on each of the first 46 devices. Use the existing seed component 916. For balanced and robust the union includes all nine readings on the reserved prefix. Count distinct devices, distinct records and startup cycles through the latest requested one-based ordinal on each used device, per frame, from startup one. Charge every ordinary assignment. Report savings relative to fixed46, separately from the earlier XMC2015 cycle and XMC2016 price comparisons. No local time or price inputs are available for M3. Do not infer its financial savings from XMC.

## Pre-scoring clarification of conditional streams

The initial interpretation of the conditional seed offsets allowed the windows to share up to 40 proposal blocks. Before scoring any physical data, separate them using 100 × (stream seed + zero-based window) + 50 + block for conditional block indices 0–49. The ordinary assignments, target counts and decision criteria are unchanged. The full files have about 1,000 records apiece. A post-window difference in record count has no effect on eligibility when the specified 19 records are present.
