# Experiment reports

[Project guide](../../README.md) · [Methods](../../METHODS.md) · [Validation plans](validation/README.md) · [Korean edition](../ko/README.md)

For the latest comparison, start with [How much historical data does a repeat measurement need?](lean48.md). Earlier reports follow the order of development. Run commands from the repository root.

## Study design and data

- [Prior work and the scope of the contribution](novelty.md)
- [Cost model in Korean won and sources for unit prices](cost.md)
- [First-boot selection and early stopping across boards](boot.md)
- [When should we correct a stopped estimate?](correction.md)
- [Estimation error on 50 TalTech SRAM PUF chips](taltech.md)

## Point correction under distribution shift

- [Why correction failed on TalTech and when to skip it](guard.md)
- [Do correction decisions survive shifts in the mean?](relative.md)
- [Does correction work when variance and distribution shape change?](robust.md)
- [What happened to the 62 conditions that trailed midpoint?](rounds.md)
- [Can we reduce both RMSE and target exceedance after stopping early?](joint.md)
- [Adjusting estimates at 24 boards and comparing two error metrics](early.md)
- [Testing a 24-board adjustment using repeated scores and position groups](evidence.md)
- [Do correction gains persist without XMC2016?](transfer.md)
- [Adjusting 24-board estimates for high variance and concentration near the extremes](damping.md)
- [Choosing between two corrections after stopping at 24 boards](selector.md)
- [Does adjusting the correction after a 24-board stop reduce the remaining losses?](refine.md)

## Ablation and family holdout

- [Chip-family holdout and simpler correction rules](compact.md)
- [Choosing correction rules from the stopping sample across chip families](route.md)
- [Correcting the stopping sample after losses on STM32 and additional distributions](shape.md)
- [Testing stopping-sample correction on XMC and TalTech](margin.md)
- [Residual error by stopping count](residual.md)

## Measurement cost and coverage

- [Minimizing measurement cost while preserving estimation accuracy](efficiency.md)
- [How often do 95% intervals cover after stopping?](intervals.md)
- [Why family transfer and rare early stops miss 95% coverage](interval_extension.md)
- [Additional measurements for a 95% interval within 48 boards](budget48.md)
- [Revisiting five early-stop failures and the XMC eight-pair audit](conditional48.md)
- [Confidence intervals without a calibration table from the measured panel](portable48.md)
- [Narrower intervals on the same 48-board budget](precision48.md)
- [Coverage across XMC campaigns and displaced UNO records](transfer48.md)
- [Consecutive starts and unlabeled UNO records](balance48.md)
- [Consecutive-start bias](center48.md)
- [Stopping bias and coverage on additional XMC startup windows](tail48.md)
- [Bias and RMSE after stopping on XMC](moment48.md)
- [XMC holdout bias at fixed width](stable48.md)
- [Narrower XMC intervals after stopping](narrow48.md)
- [XMC estimates for unseen boot windows](bridge48.md)
- [XMC bias by year and interval calibration](scale48.md)
- [Adaptive XMC intervals and three year-exclusion regressions](local48.md)
- [XMC bounded deviations and predicted absolute error](trim48.md)
- [XMC bias weighting and interval calibration by target](guard48.md)
- [XMC transfer across years and the seven bias increases](fold48.md)
- [XMC transfer and shared error controls](paired48.md)
- [XMC bias and coverage with missing training windows](resilient48.md)
- [Automatic selection between two XMC estimators](switch48.md)
- [XMC estimator selection accuracy and transfer gaps](rank48.md)
- [XMC residual correction and independent SRAM validation](residual48.md)
- [Coverage by stopping count and maximum RMSE gaps](strata48.md)
- [XMC variance and external intervals without manufacturer information](variance48.md)
- [Bias and RMSE under changes in chip composition](shift48.md)
- [Correcting bias at rare stops and under changes in chip composition](response48.md)
- [Bias and RMSE after reducing the correction](joint48.md)
- [Narrower intervals and external estimation errors](taper48.md)
- [Bias, variance and asymmetric intervals after stopping](margin48.md)
- [Automatic choice of the final correction](select48.md)
- [Composition holdouts and signed corrections](shrink48.md)
- [How much depends on middle20?](pool48.md)
- [Natural stopping and bias at 48 chips](natural48.md)
- [Refitting the correction after removing chip groups](robust48.md)
- [Bounded corrections and interval width](range48.md)
- [Independent validation on 154 IoT-LAB M3 boards](m3_48.md)
- [Why the M3 correction failed and when to use the mean](drift48.md)
- [Selection bias at a rare stop of 36 boards](selective48.md)
- [Estimation by stop and across all assignments](align48.md)
- [Transferring the estimator to other records](order48.md)
- [Variance at 36 boards and bias in the first nine records](band48.md)
- [Estimation on the original measurement scale](native48.md)
- [How much historical data does a repeat measurement need?](lean48.md)
