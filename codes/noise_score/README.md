# Variable-variance model

Compare prediction error and uncertainty calibration against fixed variance.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/noise_score/README.md) · [Analysis notebooks](../../books/noise_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [noise_score_fitVarianceFold.py](noise_score_fitVarianceFold.py) | Cross-fit dispersion on training pairs and forecast using only held-out parent information. |
| [noise_score_plotVarianceAccuracy.py](noise_score_plotVarianceAccuracy.py) | Compare measured-double error and decompose the mean forecast variance of each program. |
| [noise_score_plotVarianceCalibration.py](noise_score_plotVarianceCalibration.py) | Label empirical coverage against nominal levels and stratify 90% coverage by cell count. |
| [noise_score_plotVarianceExample.py](noise_score_plotVarianceExample.py) | Place the four measured DUSP9 and SNAI1 outcomes beside both 90% prediction intervals. |
| [noise_score_varianceContrasts.py](noise_score_varianceContrasts.py) | Resample paired forecasts together and check sensitivity to removing each parent's predictions. |
| [noise_score_varianceFigure.py](noise_score_varianceFigure.py) | Frame a labeled comparison with a consistent title, cohort description and divider. |
| [noise_score_varianceInputs.py](noise_score_varianceInputs.py) | Verify the bootstrap receipt and align every measurement to the archived development forecast. |
| [noise_score_varianceLosses.py](noise_score_varianceLosses.py) | Score marginal Gaussian predictions and retain native-unit interval endpoints for each double. |
| [noise_score_varianceMeasureArrays.py](noise_score_varianceMeasureArrays.py) | Check control identities, support and native measurements before returning the two paired bootstrap arrays. |
| [noise_score_varianceMeasureCells.py](noise_score_varianceMeasureCells.py) | Extract individual marker counts and whole libraries for development doubles and D controls. |
| [noise_score_varianceMeasureCli.py](noise_score_varianceMeasureCli.py) | Verify the frozen cohort and generate 300 stratified cell bootstraps of each measured program. |
| [noise_score_varianceMeasureDraws.py](noise_score_varianceMeasureDraws.py) | Resample whole cells within condition, lane and guide, then reuse each reference draw across conditions. |
| [noise_score_varianceModelCli.py](noise_score_varianceModelCli.py) | Fit both uncertainty models, check the historical ridge and export paired development results. |
| [noise_score_variancePredictions.py](noise_score_variancePredictions.py) | Predict each development double once per program and retain the fitted training diagnostics. |
| [noise_score_varianceRidgeForecast.py](noise_score_varianceRidgeForecast.py) | Fit a ridge correction and propagate parent draws through the full fitted forecast. |
| [noise_score_varianceSummary.py](noise_score_varianceSummary.py) | Compare point error, marginal calibration and sharpness across programs, folds and sampling depths. |
| [noise_score_varianceTrainingWeights.py](noise_score_varianceTrainingWeights.py) | Estimate precision from cross-fitted residuals and both sources of measurement noise. |
