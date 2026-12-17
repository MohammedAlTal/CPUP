# Variable-variance model

Compare prediction error and uncertainty calibration against fixed variance.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/noise_score/README.md) · [Analysis notebooks](../../books/noise_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [noise_score_contrasts.csv](noise_score_contrasts.csv) | Contrasts. Fields include `panel_id`, `metric`, `variable_minus_fixed`, `paired_p025`. |
| [noise_score_folds.csv](noise_score_folds.csv) | Folds. Fields include `panel_id`, `development_fold`, `training_pairs`, `fixed_variance`. |
| [noise_score_pairedDifferences.csv](noise_score_pairedDifferences.csv) | Paired differences. Fields include `target_a`, `target_b`, `absolute_error`, `nll`. |
| [noise_score_parentInfluence.csv](noise_score_parentInfluence.csv) | Parent influence. Fields include `excluded_parent`, `pairs_remaining`, `absolute_error`, `nll`. |
| [noise_score_plannedDepth.csv](noise_score_plannedDepth.csv) | Planned depth. Fields include `planned_cells`, `nll`, `coverage_90`, `width_90`. |
| [noise_score_pointBaselines.csv](noise_score_pointBaselines.csv) | Point baselines. Fields include `model`, `mae`, `rmse`. |
| [noise_score_predictions.csv](noise_score_predictions.csv) | Predictions. Fields include `target_a`, `target_b`, `panel_id`, `development_fold`. |
| [noise_score_scores.csv](noise_score_scores.csv) | Scores. Fields include `target_a`, `target_b`, `panel_id`, `development_fold`. |
| [noise_score_summary.csv](noise_score_summary.csv) | Summary. Fields include `scope`, `group`, `model`, `pairs`. |
| [noise_score_trainingWeights.csv](noise_score_trainingWeights.csv) | Training weights. Fields include `target_a`, `target_b`, `panel_id`, `outer_fold`. |

## Figures

| Figure | Formats |
| --- | --- |
| Accuracy | [PNG](noise_score_accuracy.png) · [SVG](noise_score_accuracy.svg) |
| Calibration | [PNG](noise_score_calibration.png) · [SVG](noise_score_calibration.svg) |
| Example | [PNG](noise_score_example.png) · [SVG](noise_score_example.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [noise_score_manifest.json](noise_score_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
