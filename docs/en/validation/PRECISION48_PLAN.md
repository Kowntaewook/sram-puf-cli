# Precision at fixed acquisition cost

[Validation plans](README.md) · [Korean edition](../../ko/validation/PRECISION48_PLAN.md) · [Original protocol](../../../validation/PRECISION48_PLAN.md)

This is internal replication after exploratory work on the same panels. We inspected development draws (including 20280403 and 20280405), varied bit counts, scale and shift formulas and tried cold anchors and replicate counts. The two designs below were chosen with knowledge of the outcomes. Freeze [the implementation](../../../src/precision48_method.py) before using seeds 20280511 and 20280521. Report both seeds and pool hits over trials. The reference is the mean of all 36 pair scores on every board in a fixed nine-record frame. Keep the original point estimate and stopping rule separate from the audit.

## Endpoints

Use the existing two-sided criterion. The entire 95% Wilson interval for simulated coverage must fit inside [94.5%, 95.5%]. Zero-width intervals count as misses. Report mean width, audit RMSE and resource use. On XMC2016 require narrower mean width at each target and passes overall and at early stopping, without increasing acquisition charges versus lean. Show exact stops separately, including failures. On UNO Temperature require a pass, narrower mean width and no increase in mean distinct records versus sample3. No new boards or repetitions beyond 48 boards in a trial. No claims of simultaneous confidence or independent hardware validation.

## XMC

Use 500,000 allocations per seed per year. Balance triples as before and score all four targets on shared allocations. On XMC2016 pair lean, fixed46, full-prefix Cornish–Fisher, 512-bit Cornish–Fisher, the stabilized rule with 128 and 512 draws and its zero-noise limit. The primary rule uses 512. Compare hits against lean. For each seed and stratum charge the union of requests on the first 5,000 qualifying draws or all if fewer. The same prefix request mask applies to every method except fixed46.

Use the first 24, 24, 30 or 36 boards at 0.5, 0.4, 0.3 or 0.2 pp. Retain nine records. Let y be each board's complete pair mean in percent, s its sample SD across the prefix, a the median of y divided by three and h = sqrt(1/n − 1/N). Draw m independent uniform pairs and addresses per board with replacement. The center is the mean mismatch percentage from those draws minus h(n/24)(s − a). The half-width is the normal 97.5th percentile times sqrt([h(na + (36 − n)s)/48]² + mean(y(100 − y))/(nm)). For the limit use the full mean and zero bit variance. These empirical coefficients use neither a reference value nor a lookup at inference. Test the primary rule and lean on XMC2015 as a reverse-year stress test. Some boards overlap.

## Arduino UNO

Use 300,000 draws per seed. On the existing ten-board temperature grid compare sample3, the same three pairs with complete scores, and the cold-anchor rule. Include the previous seeds 20280211 and 20280221 separately for diagnosis. Count sampled pairs containing the highest-mean board and level combination, selected for diagnosis only.

Always read the coldest two records A,B. Independently draw one uniform pair i,j from the other seven positions per board. On five uniformly selected distinct boards repeat this draw independently with replacement. Weight AB, the four cross pairs combined and ij by 1, 3.5 and 21 respectively, then divide by 36. Average within boards, then across boards. With k = 5 and D the differences of the repeated scores, estimate variance by (10 − k/2) sum(D²)/(200k). Use the two-sided Student critical value at k degrees of freedom. Count the union of records per board. Price neither temperature changes nor computation.

Also report a stress test swapping ranks 2 and 7 and three interleaved nine-level grids from the first 27 unused temperatures in ascending order. These are sensitivity checks on the same boards. Keep voltage, room, STM32 and TalTech protocols unchanged.
