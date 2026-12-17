# Original Norman held-out predictions

Predictions, errors and program relationships on the 27 held-out Norman pairs.

[Results and figures](../README.md) · [Repository guide](../../README.md)

## Tables

| File | Description |
| --- | --- |
| [model_tests_modelMetrics.csv](model_tests_modelMetrics.csv) | Model metrics. Fields include `model`, `n_pairs`, `standardized_mae`, `panel_id`. |
| [model_tests_pairErrors.csv](model_tests_pairErrors.csv) | Pair errors. Fields include `target_a`, `target_b`, `model`, `n_cells`. |
| [model_tests_pairedComparisons.csv](model_tests_pairedComparisons.csv) | Paired comparisons. Fields include `model`, `comparator`, `n_pairs`, `mean_standardized_advantage`. |
| [model_tests_parentSensitivity.csv](model_tests_parentSensitivity.csv) | Parent sensitivity. Fields include `model`, `comparator`, `omitted_parent`, `n_pairs_removed`. |
| [model_tests_predictionsAndOutcomes.csv](model_tests_predictionsAndOutcomes.csv) | Predictions and outcomes. Fields include `target_a`, `target_b`, `panel_id`, `single_a_score`. |
| [model_tests_programRelationships.csv](model_tests_programRelationships.csv) | Program relationships. Fields include `program_a`, `program_b`, `source`, `n_pairs`. |

## Figures

| Figure | Formats |
| --- | --- |
| Model errors | [PNG](model_tests_figuresModelErrors.png) · [SVG](model_tests_figuresModelErrors.svg) |
| Pair gains | [PNG](model_tests_figuresPairGains.png) · [SVG](model_tests_figuresPairGains.svg) |
| Program relationships | [PNG](model_tests_figuresProgramRelationships.png) · [SVG](model_tests_figuresProgramRelationships.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [model_tests_manifest.json](model_tests_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
