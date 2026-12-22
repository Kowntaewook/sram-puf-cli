[Korean edition](../../ko/validation/LOWER48_PLAN.md) · [Original](../../../validation/LOWER48_PLAN.md) · [Report](../lower48.md)

# Lower misses with a frozen upper endpoint

Reference 3f54676, issue #2. Freeze the method before evaluating stream 15. No retuning on that stream. All devices and record windows were available in development. Stream 15 is an assignment holdout, with no claim of independent hardware validation.

## Development and diagnosis

Use stream 14. Reconcile 24,974 new lower misses and 13,315 recoveries against limit48 in the paid 48-board view. On the new losses split point minus population mean into complete-measurement sampling error and the effect of using shorter readings at fixed weights. Account for changes by protection and alert status. Identify the 97 nonempty sparse cells whose absolute gap between lower and upper miss rates increased. Freeze their frame, window and target keys and separately track the remaining 199. Include switch direction, one- and two-event changes, and changes to each endpoint in isolation. Characterize selection on noisy historical extremes by measuring the same risk48 versus limit48 contrast on stream 15.

Keep the risk48 estimate and upper endpoint exactly. Only change the lower margin on its active 48-board path. Use observed contrasts between short and complete readings within the same group, scaled by measurement noise and sampling weights. No unobserved board outcomes, complete ranking, cohort or record names are inputs. Preserve 57% of the original lower floor and the 0.08 standard error minimum. Fit two models on the first 5,000 paid 48-board draws in each of 592 cells of stream 14 plus an overlapping sparse term using all 516,446 sparse draws. Compare the fit without the added contrasts, and restore the limit48 lower endpoint on all active draws, only on unprotected draws, or only on protected draws without an alert. Include both reference methods.

## Evaluation

Use the same replay as risk48 for stream 14 and seed 323007001 plus frame and window offsets for stream 15. Use 20,000 ordinary draws per natural condition and 40,000 conditional draws per reachable event. Deduplicate identical decision and paid events by counting losses only in the paid view. Label as sparse after estimation when a draw contains at most one board among the top ceiling of 5% of complete scores, using stable ties. Count unalerted draws too. Report empty subsets separately.

- Require identical schedules, bills, point errors, protection, alerts and upper endpoints compared with risk48. Enforce the 48-board cap and report upper results relative to limit48.
- Check 95% observed coverage for each supported decision and paid cell and each nonempty sparse subset. Also report one-sided Bonferroni-adjusted Wilson bounds using the existing families per frame and method. Keep conditional, sparse and natural results separate.
- Compare total lower misses and mean width in the 592 mixed paid 48-board cells. Report paired assignment uncertainty, sparse lower counts, draw-weighted sparse width, mean and maximum absolute gaps, regressions, the fixed 97 and their complement. More coverage is expected if fewer lower misses occur with the upper endpoint fixed. Do not infer a population guarantee from these simulations.
