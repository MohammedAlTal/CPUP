# Nonlinear program forecasts

Compare a small nonlinear model with the calibrated additive model.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/model_trees/README.md)

## Tables

| File | Description |
| --- | --- |
| [model_trees_depthSelection.csv](model_trees_depthSelection.csv) | Depth selection. Fields include `outer_fold`, `training_pairs`, `held_pairs`, `selected_depth`. |
| [model_trees_equalCallRecovery.csv](model_trees_equalCallRecovery.csv) | Equal call recovery. Fields include `role`, `development_fold`, `direction`, `model`. |
| [model_trees_eventLabels.csv](model_trees_eventLabels.csv) | Event labels. Fields include `role`, `pair_id`, `target_a`, `target_b`. |
| [model_trees_eventOverlap.csv](model_trees_eventOverlap.csv) | Event overlap. Fields include `role`, `direction`, `both_correct`, `nonlinear_only`. |
| [model_trees_foldErrors.csv](model_trees_foldErrors.csv) | Fold errors. Fields include `role`, `development_fold`, `model`, `n_pairs`. |
| [model_trees_innerScores.csv](model_trees_innerScores.csv) | Inner scores. Fields include `inner_fold`, `inner_train_folds`, `depth`, `validation_pairs`. |
| [model_trees_oofPredictions.csv](model_trees_oofPredictions.csv) | Oof predictions. Fields include `pair_id`, `program_id`, `target_a`, `target_b`. |
| [model_trees_outerFits.csv](model_trees_outerFits.csv) | Outer fits. Fields include `program_id`, `outer_fold`, `selected_depth`, `train_pairs`. |
| [model_trees_outerTreeNodes.csv](model_trees_outerTreeNodes.csv) | Outer tree nodes. Fields include `program_id`, `outer_fold`, `selected_depth`, `node`. |
| [model_trees_overallErrors.csv](model_trees_overallErrors.csv) | Overall errors. Fields include `role`, `model`, `n_pairs`, `n_programs`. |
| [model_trees_pairedContrasts.csv](model_trees_pairedContrasts.csv) | Paired contrasts. Fields include `role`, `reference`, `candidate`, `n_pairs`. |
| [model_trees_severityErrors.csv](model_trees_severityErrors.csv) | Severity errors. Fields include `role`, `magnitude`, `model`, `n_pairs`. |
| [model_trees_signedEvents.csv](model_trees_signedEvents.csv) | Signed events. Fields include `role`, `model`, `direction`, `n_pair_programs`. |

## Figures

| Figure | Formats |
| --- | --- |
| Nonlinear comparison | [PNG](model_trees_figuresNonlinearComparison.png) · [SVG](model_trees_figuresNonlinearComparison.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [model_trees_evaluationManifest.json](model_trees_evaluationManifest.json) | Evaluation manifest. Records the inputs, settings or checks saved for this calculation. |
| [model_trees_fitManifest.json](model_trees_fitManifest.json) | Fit manifest. Records the inputs, settings or checks saved for this calculation. |
