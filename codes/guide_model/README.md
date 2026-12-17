# Reciprocal-guide forecasts

Fit measured-panel forecasts across Wessels guide orders.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/guide_model/README.md)

## Python modules

| File | Description |
| --- | --- |
| [guide_model_fitGuidePanels.py](guide_model_fitGuidePanels.py) | Refit Wessels measured-panel predictions using opposite guide orders on the same registered pairs. |
| [guide_model_fixedTruthDesign.py](guide_model_fixedTruthDesign.py) | Match equal-depth input compositions to the same reserved cells and disjoint control reference. |
| [guide_model_forecastGuideView.py](guide_model_forecastGuideView.py) | Fit matched parent-only and assayed forecasts on one guide orientation, evaluating only its opposite. |
| [guide_model_guideDesign.py](guide_model_guideDesign.py) | Align two measured assays and three separate-cell RNA references to the same registered pair order. |
| [guide_model_package.py](guide_model_package.py) | Python package initializer. |
| [guide_model_verifyGuideReplay.py](guide_model_verifyGuideReplay.py) | Require a row-by-row match to archived no-assay and original-assay fits across three guide assignments. |
