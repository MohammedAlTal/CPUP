# Errors by response direction

Locate errors by the directions of the parent responses and the observed departure from addition.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/error_signs/README.md)

## Python modules

| File | Description |
| --- | --- |
| [error_signs_checkDirectionSensitivity.py](error_signs_checkDirectionSensitivity.py) | Check Norman development error strata using disjoint cells, small-parent and large-departure thresholds. |
| [error_signs_developmentForecasts.py](error_signs_developmentForecasts.py) | Align the two archived forecasts to the frozen development pairs, folds and endpoints. |
| [error_signs_directionSensitivity.py](error_signs_directionSensitivity.py) | Assess signs in disjoint halves and summarize the effect of small parents and large departures. |
| [error_signs_directionSummaries.py](error_signs_directionSummaries.py) | Resample whole pairs jointly across strata and estimate differences in calibrated MAE. |
| [error_signs_evaluateDirections.py](error_signs_evaluateDirections.py) | Trace the calibrated sum's held-fold errors by parent directions and departures from addition. |
| [error_signs_labelProgramErrors.py](error_signs_labelProgramErrors.py) | Label parent signs and signed departures, then measure calibrated and additive errors. |
| [error_signs_measureDisjointHalves.py](error_signs_measureDisjointHalves.py) | Split eligible cells within condition and lane and score each half against its own controls. |
| [error_signs_package.py](error_signs_package.py) | Error analysis of calibrated forecasts on Norman development pairs. |
| [error_signs_pairStrata.py](error_signs_pairStrata.py) | Average endpoints within a pair for every marginal, joint and overall direction group. |
| [error_signs_plotDirectionErrors.py](error_signs_plotDirectionErrors.py) | Draw the four parent-direction and observed-double error groups from the released summary. |
| [error_signs_summarizeDirectionSensitivity.py](error_signs_summarizeDirectionSensitivity.py) | Average error within each contributing pair and count observed and predicted signed events. |
