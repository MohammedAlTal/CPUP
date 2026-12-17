# Local adaptation estimates

Score transferred and locally fitted models across local training budgets.

[Analysis code](../README.md) · [Repository guide](../../README.md)

## Python modules

| File | Description |
| --- | --- |
| [local_score_firstSustained.py](local_score_firstSustained.py) | Identify the first tested budget meeting the criterion at every subsequent budget. |
| [local_score_omitParent.py](local_score_omitParent.py) | Recompute point recovery after excluding all evaluation pairs sharing each parent gene. |
| [local_score_package.py](local_score_package.py) | Evaluate learning curves for local calibration of cross-screen forecasts. |
| [local_score_pairBootstrap.py](local_score_pairBootstrap.py) | Resample whole held-out pairs within their fixed fold, keeping original fold sizes. |
| [local_score_recoveryBounds.py](local_score_recoveryBounds.py) | Construct simultaneous one-sided 95% lower bounds across a fixed budget grid. |
| [local_score_reviewAdaptation.py](local_score_reviewAdaptation.py) | Score budgeted local ridge fitting and adaptation on the same held-out double perturbations. |
| [local_score_summarizeCurve.py](local_score_summarizeCurve.py) | Summarize one screen and assay by paired budget, keeping training draws and test pairs distinct. |
