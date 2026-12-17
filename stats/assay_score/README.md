# Comparison of measured panels

Identify which panel predicts each hidden program group most effectively.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/assay_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [assay_score_assayGroupGains.csv](assay_score_assayGroupGains.csv) | Assay group gains. Fields include `endpoint_group`, `model`, `assay`, `rank`. |
| [assay_score_baselineReplay.csv](assay_score_baselineReplay.csv) | Baseline replay. Fields include `assay`, `model`, `max_native_error`, `matched_scores`. |
| [assay_score_groupLeaders.csv](assay_score_groupLeaders.csv) | Group leaders. Fields include `endpoint_group`, `model`, `assay`, `runner_up`. |
| [assay_score_pairGroupLosses.csv.gz](assay_score_pairGroupLosses.csv.gz) | Pair group losses. Fields include `pair_id`, `development_fold`, `assay`, `endpoint_group`. |
| [assay_score_pairwiseAssays.csv](assay_score_pairwiseAssays.csv) | Pairwise assays. Fields include `endpoint_group`, `model`, `first`, `second`. |
| [assay_score_sensitivity.csv](assay_score_sensitivity.csv) | Sensitivity. Fields include `model`, `check`, `assay`, `endpoint_group`. |
| [assay_score_trainingSelectedForecasts.csv](assay_score_trainingSelectedForecasts.csv) | Training selected forecasts. Fields include `endpoint_group`, `model`, `reference`, `n_pairs`. |

## Figures

| Figure | Formats |
| --- | --- |
| Norman panel group network | [PNG](assay_score_figuresNormanPanelGroupNetwork.png) · [SVG](assay_score_figuresNormanPanelGroupNetwork.svg) |
| Panel group heatmap | [PNG](assay_score_figuresPanelGroupHeatmap.png) · [SVG](assay_score_figuresPanelGroupHeatmap.svg) |
| Wessels panel group network | [PNG](assay_score_figuresWesselsPanelGroupNetwork.png) · [SVG](assay_score_figuresWesselsPanelGroupNetwork.svg) |
