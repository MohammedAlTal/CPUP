# Development-set addition

Evaluate the sum of the single-gene responses on observed Norman development pairs.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/train_addit/README.md)

## Tables

| File | Description |
| --- | --- |
| [train_addit_developmentAddition.csv](train_addit_developmentAddition.csv) | Development addition. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [train_addit_developmentLabels.csv](train_addit_developmentLabels.csv) | Development labels. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [train_addit_developmentLaneCounts.csv](train_addit_developmentLaneCounts.csv) | Development lane counts. Fields include `condition_role`, `target_a`, `target_b`, `gemgroup`. |
| [train_addit_developmentMarkerEffects.csv](train_addit_developmentMarkerEffects.csv) | Development marker effects. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [train_addit_developmentMetrics.csv](train_addit_developmentMetrics.csv) | Development metrics. Fields include `scope`, `panel_id`, `n_pairs`, `n_programs`. |
| [train_addit_developmentPairErrors.csv](train_addit_developmentPairErrors.csv) | Development pair errors. Fields include `target_a`, `target_b`, `development_fold`, `n_programs`. |
| [train_addit_lockedTestAddition.csv](train_addit_lockedTestAddition.csv) | Locked test addition. Fields include `target_a`, `target_b`, `split`, `panel_id`. |
| [train_addit_singleScoreScales.csv](train_addit_singleScoreScales.csv) | Single score scales. Fields include `panel_id`, `n_single_targets`, `single_rms`, `scale`. |

## Figures

| Figure | Formats |
| --- | --- |
| Addition errors | [PNG](train_addit_figuresAdditionErrors.png) · [SVG](train_addit_figuresAdditionErrors.svg) |
| Addition examples | [PNG](train_addit_figuresAdditionExamples.png) · [SVG](train_addit_figuresAdditionExamples.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [train_addit_manifest.json](train_addit_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
