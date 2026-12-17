# Single-perturbation responses

Measure program changes after one gene is perturbed.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/genes_shift/README.md) · [Analysis notebooks](../../books/genes_shift/README.md)

## Tables

| File | Description |
| --- | --- |
| [genes_shift_halfScores.csv](genes_shift_halfScores.csv) | Half scores. Fields include `seed`, `target`, `panel_id`, `role`. |
| [genes_shift_laneQc.csv](genes_shift_laneQc.csv) | Lane QC. Fields include `gemgroup`, `condition_role`, `condition`, `n_cells`. |
| [genes_shift_markerEffects.csv](genes_shift_markerEffects.csv) | Marker effects. Fields include `target`, `panel_id`, `role`, `marker`. |
| [genes_shift_markerOmissions.csv](genes_shift_markerOmissions.csv) | Marker omissions. Fields include `target`, `panel_id`, `marker`, `full_score`. |
| [genes_shift_omissionSummary.csv](genes_shift_omissionSummary.csv) | Omission summary. Fields include `panel_id`, `marker`, `n_targets`, `n_reversals`. |
| [genes_shift_repeatability.csv](genes_shift_repeatability.csv) | Repeatability. Fields include `panel_id`, `role`, `n_targets`, `n_splits`. |
| [genes_shift_repeatabilityBySeed.csv](genes_shift_repeatabilityBySeed.csv) | Repeatability by seed. Fields include `seed`, `panel_id`, `role`, `n_targets`. |
| [genes_shift_responses.csv](genes_shift_responses.csv) | Responses. Fields include `target`, `panel_id`, `role`, `n_markers`. |

## Figures

| Figure | Formats |
| --- | --- |
| Marker coverage | [PNG](genes_shift_figuresMarkerCoverage.png) · [SVG](genes_shift_figuresMarkerCoverage.svg) |
| Marker influence | [PNG](genes_shift_figuresMarkerInfluence.png) · [SVG](genes_shift_figuresMarkerInfluence.svg) |
| Panel membership | [PNG](genes_shift_figuresPanelMembership.png) · [SVG](genes_shift_figuresPanelMembership.svg) |
| Single responses | [PNG](genes_shift_figuresSingleResponses.png) · [SVG](genes_shift_figuresSingleResponses.svg) |
| Split half repeatability | [PNG](genes_shift_figuresSplitHalfRepeatability.png) · [SVG](genes_shift_figuresSplitHalfRepeatability.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [genes_shift_manifest.json](genes_shift_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
