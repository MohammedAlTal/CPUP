# Development-set ridge correction

Fit and evaluate the ridge correction out of fold on the Norman development pairs.

[Results and figures](../README.md) · [Repository guide](../../README.md)

## Tables

| File | Description |
| --- | --- |
| [train_ridge_foldFits.csv](train_ridge_foldFits.csv) | Fold fits. Fields include `development_fold`, `panel_id`, `n_train_pairs`, `n_heldout_pairs`. |
| [train_ridge_foldMetrics.csv](train_ridge_foldMetrics.csv) | Fold metrics. Fields include `development_fold`, `n_pairs`, `addition_standardized_mae`, `ridge_standardized_mae`. |
| [train_ridge_oofPredictions.csv](train_ridge_oofPredictions.csv) | Oof predictions. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [train_ridge_pairErrors.csv](train_ridge_pairErrors.csv) | Pair errors. Fields include `target_a`, `target_b`, `development_fold`, `n_programs`. |
| [train_ridge_programMetrics.csv](train_ridge_programMetrics.csv) | Program metrics. Fields include `scope`, `panel_id`, `n_pairs`, `addition_standardized_mae`. |

## Figures

| Figure | Formats |
| --- | --- |
| Dusp9 snai1 | [PNG](train_ridge_figuresDusp9Snai1.png) · [SVG](train_ridge_figuresDusp9Snai1.svg) |
| Ridge errors | [PNG](train_ridge_figuresRidgeErrors.png) · [SVG](train_ridge_figuresRidgeErrors.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [train_ridge_manifest.json](train_ridge_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
