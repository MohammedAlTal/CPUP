# Program-feature ablation

Compare contributions from the sum, difference and product of the parent responses.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/input_terms/README.md) · [Analysis notebooks](../../books/input_terms/README.md)

## Tables

| File | Description |
| --- | --- |
| [input_terms_foldFits.csv](input_terms_foldFits.csv) | Fold fits. Fields include `program_id`, `model`, `held_fold`, `train_pairs`. |
| [input_terms_measurements.csv](input_terms_measurements.csv) | Measurements. Fields include `pair_id`, `target_a`, `target_b`, `development_fold`. |
| [input_terms_modelMetrics.csv](input_terms_modelMetrics.csv) | Model metrics. Fields include `role`, `model`, `programs`, `pairs`. |
| [input_terms_oofPredictions.csv](input_terms_oofPredictions.csv) | Oof predictions. Fields include `pair_id`, `target_a`, `target_b`, `development_fold`. |
| [input_terms_pairErrors.csv](input_terms_pairErrors.csv) | Pair errors. Fields include `role`, `pair_id`, `target_a`, `target_b`. |
| [input_terms_pairedContrasts.csv](input_terms_pairedContrasts.csv) | Paired contrasts. Fields include `role`, `reference`, `candidate`, `delta_mae`. |
| [input_terms_parentOmission.csv](input_terms_parentOmission.csv) | Parent omission. Fields include `role`, `reference`, `candidate`, `omitted_target`. |
| [input_terms_programMetrics.csv](input_terms_programMetrics.csv) | Program metrics. Fields include `role`, `program_id`, `endpoint_label`, `model`. |
| [input_terms_singleScores.csv](input_terms_singleScores.csv) | Single scores. Fields include `target`, `aminoacyl_trna_synthetases`, `ap1_immediate_early`, `apoptosis_regulators`. |

## Figures

| Figure | Formats |
| --- | --- |
| Feature error by fold | [PNG](input_terms_figuresFeatureErrorByFold.png) · [SVG](input_terms_figuresFeatureErrorByFold.svg) |
| Feature gain by program | [PNG](input_terms_figuresFeatureGainByProgram.png) · [SVG](input_terms_figuresFeatureGainByProgram.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [input_terms_manifest.json](input_terms_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
