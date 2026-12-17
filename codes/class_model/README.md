# Models for the five panel families

Compare ridge, the repeatability-weighted ensemble and reference models across families.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/class_model/README.md)

## Python modules

| File | Description |
| --- | --- |
| [class_model_evaluateFrozen.py](class_model_evaluateFrozen.py) | Join one historical release to the already-frozen forecasts, verifying hashes before reading outcomes. |
| [class_model_featureBlock.py](class_model_featureBlock.py) | Append the same nine projected-family features to every anchor's three symmetric own features. |
| [class_model_fitFamilies.py](class_model_fitFamilies.py) | Forecast fixed common anchors and each family's own panels without reading historical double outcomes. |
| [class_model_fitParentComponents.py](class_model_fitParentComponents.py) | Fit three standardized PCs on training-parent targets and project every full and half single. |
| [class_model_forecastGroup.py](class_model_forecastGroup.py) | Cross-fit ridge and ensemble weights on this family, then freeze any prediction-only test rows. |
| [class_model_innerWeightTerms.py](class_model_innerWeightTerms.py) | Collect pair-fold inner predictions and split-half discrepancies before fitting v1 mixture weights. |
| [class_model_package.py](class_model_package.py) | Cross-fitted program-family ridge corrections and repeatability-weighted ensembles. |
| [class_model_ridgeCoefficients.py](class_model_ridgeCoefficients.py) | Fit the frozen ridge correction independently for all output programs in one batch. |
| [class_model_scopePredictions.py](class_model_scopePredictions.py) | Fit training-only ridge and calibrated sum, then score full parents and their disjoint half differences. |
| [class_model_verifyRidgeReplay.py](class_model_verifyRidgeReplay.py) | Rebuild the original v1 ridge and ten-split ensemble separately on every common anchor in both screens. |
