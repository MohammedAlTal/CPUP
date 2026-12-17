# Models with rotating measured panels

Fit hidden-program predictions for each choice of measured panel.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/assay_model/README.md)

## Python modules

| File | Description |
| --- | --- |
| [assay_model_assayForecasts.py](assay_model_assayForecasts.py) | Predict each hidden fold and score candidate assay and rank choices using only the other four folds. |
| [assay_model_fitOrientation.py](assay_model_fitOrientation.py) | Fit pair-honest forecasts and inner assay-selection losses for one center-to-truth orientation. |
| [assay_model_fitRotation.py](assay_model_fitRotation.py) | Fit and evaluate fixed-budget measured panels on the frozen Norman or Wessels pair folds. |
| [assay_model_package.py](assay_model_package.py) | Python package initializer. |
| [assay_model_rankOneSlopes.py](assay_model_rankOneSlopes.py) | Profile out parent coefficients and fit one common two-score direction on training pairs. |
| [assay_model_sharedDesign.py](assay_model_sharedDesign.py) | Validate the cell and pair budgets, then build identical parent features for every measured assay. |
| [assay_model_verifyOriginal.py](assay_model_verifyOriginal.py) | Independently align and replay the original no-panel and measured-panel forecasts for both models. |
