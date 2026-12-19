# Validation plans

[Experiment reports](../README.md) · [Korean edition](../../ko/validation/README.md)

These reading copies accompany the [original validation files](../../../validation/). Reproduction uses the original paths and hashes. Each plan links to its original.

## External data and distribution shifts

- [TalTech external validation protocol](TALTECH_PROTOCOL.md)
- [Fixed conditions for changes in dispersion and distribution shape](DISTRIBUTION_PLAN.md)
- [Correction under changes in round assignment and distributions](ROUND_PLAN.md)
- [Reweighting the extremes in wide samples](BALANCED_PLAN.md)
- [Joint comparison of RMSE and target exceedance rates](JOINT_PLAN.md)
- [Follow-up comparison by stopping size](JOINT_REFINEMENT.md)
- [Correction at the first stopping point and evaluation on fixed sets](EARLY_PLAN.md)
- [Correction using repeat differences and separation of round groups](EVIDENCE_PLAN.md)
- [Correction validation on panels excluding XMC2016](TRANSFER_PLAN.md)
- [Testing base correction under dispersion and concentration at both extremes](DAMPING_PLAN.md)
- [Automatic correction selection](SELECTOR_PLAN.md)
- [Testing correction magnitude after selection](REFINE_PLAN.md)

## Family holdout and residual error

- [Family holdout and ablation of the final correction rules](COMPACT_PLAN.md)
- [Selecting corrections from observed scores](ROUTE_PLAN.md)
- [Correction based on the shape of the sample at stopping](SHAPE_PLAN.md)
- [Reducing residual error by family](MARGIN_PLAN.md)
- [Residual error by stopping size and validation with fixed parameters](RESIDUAL_PLAN.md)
- [Additional check without first-round reinforcement](RESIDUAL_CHECK.md)

## Cost and uncertainty

- [Minimizing cost while preserving accuracy](EFFICIENCY_PLAN.md)
- [Coverage of 95% intervals after early stopping](INTERVAL_PLAN.md)
- [Rechecking 95% intervals for family transfer and rare stops](INTERVAL_EXTENSION_PLAN.md)
- [Additional precision check for STM32 stopping at 48 boards at 0.4 pp](INTERVAL_RARE_CHECK.md)
- [Rechecking the selected independent-pair validation method](INTERVAL_AUDIT_CHECK.md)

## Audits with at most 48 boards

- [Evaluating measurement cost and coverage under a 48-board cap](BUDGET48_PLAN.md)
- [Sensitivity analysis after the first 48-board evaluation](BUDGET48_CHECK.md)
- [Improving early-stop intervals within 48 boards](CONDITIONAL48_PLAN.md)
- [Additional precision check for XMC stops at 36 boards](CONDITIONAL48_CHECK.md)
- [Locked evaluation of intervals without a target calibration table](PORTABLE48_PLAN.md)
- [Follow-up after observing the locked results](PORTABLE48_FOLLOWUP.md)
- [Confirmation of lower-cost choices](PORTABLE48_BUDGET.md)
- [Narrower intervals at fixed acquisition cost](PRECISION48_PLAN.md)
- [Follow-up by stopping count and temperature pair](PRECISION48_FOLLOWUP.md)
- [Transfer and stopping under the existing budget](TRANSFER48_PLAN.md)
- [Consecutive starts and unreliable temperatures](TRANSFER48_FOLLOWUP.md)
- [Consecutive starts and unordered board samples](BALANCE48_PLAN.md)
- [Bias of the consecutive-start audit center](CENTER48_PLAN.md)
- [Stopping count and tail calibration for XMC](TAIL48_PLAN.md)
- [Reducing stopping bias and RMSE under a coverage floor](MOMENT48_PLAN.md)
- [XMC year and boot-window sensitivity at fixed width](STABLE48_PLAN.md)
- [XMC center and width after joint regressions](NARROW48_PLAN.md)
- [Transporting the XMC interval center to an unseen boot window](BRIDGE48_PLAN.md)
- [XMC year exclusion and calibration of interval width](SCALE48_PLAN.md)
- [Adaptive XMC intervals and three year-exclusion regressions](LOCAL48_PLAN.md)
- [XMC bounded deviations and predicted absolute error](TRIM48_PLAN.md)
- [XMC bias weighting and interval calibration by target](GUARD48_PLAN.md)
- [XMC transfer across years and the seven bias increases](FOLD48_PLAN.md)
- [XMC follow-up for transfer coverage](FOLD48_FOLLOWUP.md)
- [XMC paired error and width validation](PAIRED48_PLAN.md)
- [XMC follow-up for the transfer trade-off](PAIRED48_FOLLOWUP.md)
- [XMC validation with one source window missing](RESILIENT48_PLAN.md)
- [Automatic XMC verification center selection](SWITCH48_PLAN.md)
- [XMC paired ranking validation](RANK48_PLAN.md)
- [XMC residual correction and independent SRAM validation plan](RESIDUAL48_PLAN.md)
- [Coverage by stopping count and maximum RMSE gaps plan](STRATA48_PLAN.md)
- [AuthentiMem coverage by stopping count](STRATA48_EXTERNAL.md)
- [Conditional coverage and variance control on XMC](VARIANCE48_PLAN.md)
- [Coverage with no manufacturer inputs](VARIANCE48_EXTERNAL.md)
- [Sensitivity to the share of low scores](VARIANCE48_MIXTURE.md)
- [XMC checks after eight joint regressions](SHIFT48_PLAN.md)
- [Composition sensitivity without fixed historical frequencies](SHIFT48_MIXTURE.md)
- [Follow-up on removal of upper scores](SHIFT48_FOLLOWUP.md)
- [Ablation of the observed range constraint](SHIFT48_ABLATION.md)
- [XMC response to excessive correction at the final stop](RESPONSE48_PLAN.md)
- [Paired external estimates after 19 joint regressions](RESPONSE48_EXTERNAL.md)
- [Protect earlier composition gains](RESPONSE48_STABLE.md)
