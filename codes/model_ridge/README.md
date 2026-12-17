# Ridge prediction

Fit and evaluate corrections to the additive single-gene baseline.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Analysis notebooks](../../books/model_ridge/README.md)

## Python modules

| File | Description |
| --- | --- |
| [model_ridge_crossValidateRidge.py](model_ridge_crossValidateRidge.py) | Hold out each frozen fold in turn and predict its four program corrections from parent singles. |
| [model_ridge_developmentRidgeAnalysis.py](model_ridge_developmentRidgeAnalysis.py) | Verify the frozen inputs, predict each development fold and save its ridge comparison. |
| [model_ridge_developmentRidgeCli.py](model_ridge_developmentRidgeCli.py) | Read the development release locations and write the five-fold ridge results. |
| [model_ridge_developmentRidgePath.py](model_ridge_developmentRidgePath.py) | Fit all penalties and residual columns on training pairs with equal weight per pair. |
| [model_ridge_fitEmbeddingRidge.py](model_ridge_fitEmbeddingRidge.py) | Standardize on training cells, fit each ridge penalty and predict the evaluation cells. |
| [model_ridge_fitRidgeFold.py](model_ridge_fitRidgeFold.py) | Scale features on the training rows, fit penalized slopes and predict corrections for held-out rows. |
| [model_ridge_plotDevelopmentRidgeExample.py](model_ridge_plotDevelopmentRidgeExample.py) | Compare the held-out ridge correction with the measured departure from addition for DUSP9 + SNAI1. |
| [model_ridge_plotDevelopmentRidgeMetrics.py](model_ridge_plotDevelopmentRidgeMetrics.py) | Show each program’s labeled out-of-fold errors and count the pairs that ridge predicted more closely. |
| [model_ridge_ridgeDevelopmentRows.py](model_ridge_ridgeDevelopmentRows.py) | Align all development outcomes and parent responses with their frozen folds and single-response scales. |
| [model_ridge_summarizeDevelopmentRidge.py](model_ridge_summarizeDevelopmentRidge.py) | Compare the two absolute errors on the same held-out pairs, programs and folds. |
| [model_ridge_tuneDevelopmentRidge.py](model_ridge_tuneDevelopmentRidge.py) | Choose one penalty per design by pooling inner validation errors on full-parent forecasts. |
