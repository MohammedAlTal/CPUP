# Original Norman model freeze

Frozen settings selected before opening the original 27 Norman test pairs.

[Results and figures](../README.md) · [Repository guide](../../README.md)

## Documents

| File | Description |
| --- | --- |
| [model_fixed_amendment.txt](model_fixed_amendment.txt) | Exact signed protocol preserved by the freeze checksum. The [reading copy](../../mkdwn/score_notes/score_notes_v1Amendment.md) links to the current design documents. |

## Tables

| File | Description |
| --- | --- |
| [model_fixed_developmentModelMetrics.csv](model_fixed_developmentModelMetrics.csv) | Model metrics. Fields include `model`, `n_pairs`, `standardized_mae`, `panel_id`. |
| [model_fixed_developmentPairErrors.csv](model_fixed_developmentPairErrors.csv) | Pair errors. Fields include `target_a`, `target_b`, `development_fold`, `model`. |
| [model_fixed_developmentPairedComparisons.csv](model_fixed_developmentPairedComparisons.csv) | Paired comparisons. Fields include `model`, `comparator`, `n_pairs`, `mean_standardized_advantage`. |
| [model_fixed_developmentParentSensitivity.csv](model_fixed_developmentParentSensitivity.csv) | Parent sensitivity. Fields include `model`, `comparator`, `omitted_parent`, `n_pairs_removed`. |
| [model_fixed_developmentPredictions.csv](model_fixed_developmentPredictions.csv) | Development predictions. Fields include `target_a`, `target_b`, `panel_id`, `single_a_score`. |
| [model_fixed_developmentProgramRelationships.csv](model_fixed_developmentProgramRelationships.csv) | Program relationships. Fields include `program_a`, `program_b`, `source`, `n_pairs`. |
| [model_fixed_lockedPredictions.csv](model_fixed_lockedPredictions.csv) | Locked predictions. Fields include `target_a`, `target_b`, `panel_id`, `single_a_score`. |
| [model_fixed_ridgeFits.csv](model_fixed_ridgeFits.csv) | Ridge fits. Fields include `outer_fold`, `panel_id`, `n_train_pairs`, `scale`. |
| [model_fixed_weights.csv](model_fixed_weights.csv) | Weights. Fields include `outer_fold`, `panel_id`, `calibration_slope`, `n_train_pairs`. |

## Figures

| Figure | Formats |
| --- | --- |
| Model errors | [PNG](model_fixed_developmentFiguresModelErrors.png) · [SVG](model_fixed_developmentFiguresModelErrors.svg) |
| Program relationships | [PNG](model_fixed_developmentFiguresProgramRelationships.png) · [SVG](model_fixed_developmentFiguresProgramRelationships.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [model_fixed_manifest.json](model_fixed_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
| [model_fixed_v1Freeze.sha256](model_fixed_v1Freeze.sha256) | Recorded SHA-256 digest for checking the frozen file. |
| [model_fixed_v1Unblinding.json](model_fixed_v1Unblinding.json) | V1 unblinding. |
