# Cross-panel evaluation

Assess the gain from measuring a panel in the double perturbation.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/panel_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [panel_score_conditionalLinks.csv](panel_score_conditionalLinks.csv) | Conditional links. Fields include `panel_id`, `conditional_mae_gain`, `pairs_with_lower_error`, `median_standardized_beta`. |
| [panel_score_hiddenProgramGroups.csv](panel_score_hiddenProgramGroups.csv) | Hidden program groups. Fields include `panel_id`, `endpoint_group`, `role`. |
| [panel_score_overall.csv](panel_score_overall.csv) | Overall. Fields include `dataset`, `scenario`, `seed`, `n_programs`. |
| [panel_score_pairErrors.csv.gz](panel_score_pairErrors.csv.gz) | Pair errors. Fields include `pair_id`, `target_a`, `target_b`, `development_fold`. |
| [panel_score_parentSensitivity.csv](panel_score_parentSensitivity.csv) | Parent sensitivity. Fields include `dataset`, `model`, `omitted_parent`, `n_pairs`. |
| [panel_score_primaryBreakdown.csv](panel_score_primaryBreakdown.csv) | Primary breakdown. Fields include `dataset`, `level`, `name`, `n_programs`. |
| [panel_score_primaryCorrelations.csv](panel_score_primaryCorrelations.csv) | Primary correlations. Fields include `dataset`, `input_half`, `model`, `view`. |
| [panel_score_primaryEvents.csv](panel_score_primaryEvents.csv) | Primary events. Fields include `dataset`, `input_half`, `model`, `direction`. |
| [panel_score_sensitivityContrasts.csv](panel_score_sensitivityContrasts.csv) | Sensitivity contrasts. Fields include `dataset`, `model`, `comparison`, `n_pairs`. |

## Figures

| Figure | Formats |
| --- | --- |
| Conditional predictive links | [PNG](panel_score_figuresConditionalPredictiveLinks.png) · [SVG](panel_score_figuresConditionalPredictiveLinks.svg) |
| Measured panel gain | [PNG](panel_score_figuresMeasuredPanelGain.png) · [SVG](panel_score_figuresMeasuredPanelGain.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [panel_score_modelReplay.json](panel_score_modelReplay.json) | Model replay. |
