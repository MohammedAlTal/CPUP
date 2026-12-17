# Measurement-error-aware networks

Compare residual networks with and without adjustment for measurement error.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/noise_model/README.md) · [Analysis notebooks](../../books/noise_model/README.md)

## Python modules

| File | Description |
| --- | --- |
| [noise_model_errorCli.py](noise_model_errorCli.py) | Estimate repeatable networks and score them on disjoint measurement blocks in both screens. |
| [noise_model_errorCross.py](noise_model_errorCross.py) | Return the mean within-view rank network and the symmetrized cross-view rank covariance. |
| [noise_model_errorDeal.py](noise_model_errorDeal.py) | Deal every cell once, rotating assignments across the lane strata of each target or array. |
| [noise_model_errorEstimates.py](noise_model_errorEstimates.py) | Discount cross-view eigenmodes that depend heavily on one perturbation parent. |
| [noise_model_errorEvaluate.py](noise_model_errorEvaluate.py) | Reverse disjoint fit and validation views and keep each allocation as one descriptive repeat. |
| [noise_model_errorFigures.py](noise_model_errorFigures.py) | Render reproducibility, shared subtraction and the two screen-specific networks. |
| [noise_model_errorNorman.py](noise_model_errorNorman.py) | Repartition the same development cells 50 times with four disjoint views per seed. |
| [noise_model_errorNormanCells.py](noise_model_errorNormanCells.py) | Read the verified development-only extract and check all S and D reference barcodes. |
| [noise_model_errorNormanViews.py](noise_model_errorNormanViews.py) | Deal each condition's lane and guide strata into four disjoint views and remeasure native shifts. |
| [noise_model_errorSimulation.py](noise_model_errorSimulation.py) | Measure squared error against known population rank covariances under Gaussian cell noise. |
| [noise_model_errorSubtraction.py](noise_model_errorSubtraction.py) | Isolate the agreement introduced by using the same parent estimate in two residuals. |
