# Cross-panel prediction

Predict other programs after measuring one panel in a double perturbation.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/panel_model/README.md)

## Python modules

| File | Description |
| --- | --- |
| [panel_model_familyComponents.py](panel_model_familyComponents.py) | Fit the previously leading family’s three PCs on the parent targets of each training scope. |
| [panel_model_fitCrossPanel.py](panel_model_fitCrossPanel.py) | Fit the cross-panel orientation and sensitivity comparisons from disjoint-cell measurements. |
| [panel_model_foldDonors.py](panel_model_foldDonors.py) | Cyclically reassign whole center vectors within each fixed fold independently of RNA. |
| [panel_model_forecastOrientation.py](panel_model_forecastOrientation.py) | Predict opposite-half hidden RNA using the same parent features with true, absent or shuffled center RNA. |
| [panel_model_heldPredictions.py](panel_model_heldPredictions.py) | Fit each pair fold and its nested weights; retain one held-out forecast per pair and endpoint. |
| [panel_model_measurementScenarios.py](panel_model_measurementScenarios.py) | Enumerate prespecified disjoint-cell tests without selecting any partition by results. |
| [panel_model_package.py](panel_model_package.py) | Held-pair forecasts of marker-disjoint RNA readouts from a measured center panel. |
