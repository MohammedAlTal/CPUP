# Training with cell halves

Compare training with same-half and opposite-half single-perturbation measurements.

[Results and figures](../README.md) · [Repository guide](../../README.md)

## Tables

| File | Description |
| --- | --- |
| [split_train_contrasts.csv](split_train_contrasts.csv) | Contrasts. Fields include `scope`, `panel_id`, `n_pairs`, `first`. |
| [split_train_errors.csv](split_train_errors.csv) | Errors. Fields include `scope`, `panel_id`, `n_pairs`, `model`. |
| [split_train_parentHoldouts.csv](split_train_parentHoldouts.csv) | Parent holdouts. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [split_train_predictions.csv](split_train_predictions.csv) | Predictions. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [split_train_relationships.csv](split_train_relationships.csv) | Relationships. Fields include `program_a`, `program_b`, `model`, `n_pairs`. |
| [split_train_tuning.csv](split_train_tuning.csv) | Tuning. Fields include `holdout`, `panel_id`, `design`, `training_pairs`. |

## Figures

| Figure | Formats |
| --- | --- |
| Parent training | [PNG](split_train_parentTraining.png) · [SVG](split_train_parentTraining.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [split_train_manifest.json](split_train_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
