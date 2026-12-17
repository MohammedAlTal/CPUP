# Repeatability-weighted ensemble

Fit weights on development data and compare the components of the original ensemble.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Analysis notebooks](../../books/blend_model/README.md)

## Python modules

| File | Description |
| --- | --- |
| [blend_model_crossFitWeightTerms.py](blend_model_crossFitWeightTerms.py) | Predict each inner fold and accumulate the accuracy and split-half terms for its mixture weight. |
| [blend_model_ensembleDisplay.py](blend_model_ensembleDisplay.py) | Model and program labels used in the Norman ensemble comparisons. |
| [blend_model_ensembleHalfFeatures.py](blend_model_ensembleHalfFeatures.py) | Build matching parent features for both disjoint cell halves in each of the ten splits. |
| [blend_model_ensemblePairedComparisons.py](blend_model_ensemblePairedComparisons.py) | Compare each ensemble to its baselines using matched pairs, resampling and parent removal. |
| [blend_model_ensembleParentFeatures.py](blend_model_ensembleParentFeatures.py) | Combine scaled parent shifts into their sum, absolute difference and product. |
| [blend_model_ensembleProgramRelationships.py](blend_model_ensembleProgramRelationships.py) | Correlate each pair of programs across the same double activations for RNA and each forecast. |
| [blend_model_ensembleV1Cli.py](blend_model_ensembleV1Cli.py) | Freeze the development-trained ensemble or evaluate the frozen test release. |
| [blend_model_evaluateEnsemble.py](blend_model_evaluateEnsemble.py) | Align forecasts with measured double shifts and score the eight models on identical pairs and programs. |
| [blend_model_evaluateFrozenV1.py](blend_model_evaluateFrozenV1.py) | Read test RNA once for a verified freeze, archive the labels, then evaluate all frozen forecasts together. |
| [blend_model_fitEnsembleWeights.py](blend_model_fitEnsembleWeights.py) | Fit shared, program-specific and repeatability-penalized weights from cross-fitted training terms. |
| [blend_model_fitV1Ensemble.py](blend_model_fitV1Ensemble.py) | Train nested development ensembles, refit on all development pairs and forecast the locked pairs. |
| [blend_model_freezeV1Ensemble.py](blend_model_freezeV1Ensemble.py) | Fit from development inputs, score out-of-fold forecasts and freeze the forecasts for the 27 test pairs. |
| [blend_model_plotEnsemblePairGains.py](blend_model_plotEnsemblePairGains.py) | Label every pair's change in mean standardized error under the penalized ensemble. |
| [blend_model_plotEnsemblePerformance.py](blend_model_plotEnsemblePerformance.py) | Rank every model by error and compare the two program-specific blends for each readout. |
| [blend_model_plotEnsembleRelationships.py](blend_model_plotEnsembleRelationships.py) | Display measured and predicted rank correlations for all six program pairs on one fixed scale. |
| [blend_model_predictV1Models.py](blend_model_predictV1Models.py) | Apply one frozen set of weights and ridge coefficients to parent-only inputs in native log₂ units. |
| [blend_model_v1ReleaseFiles.py](blend_model_v1ReleaseFiles.py) | Hash every release artifact except the directory's own manifest. |
| [blend_model_verifiedV1Freeze.py](blend_model_verifiedV1Freeze.py) | Verify the freeze receipt, file bytes, model parameters and complete outcome-free forecasts. |
| [blend_model_writeV1Comparison.py](blend_model_writeV1Comparison.py) | Score the same predictions against one label table and save the paired comparisons and figures. |
