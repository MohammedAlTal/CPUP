# Five-family comparison

Compare the families on a common set of hidden RNA outcomes.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/class_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [class_score_developmentInputReliability.csv](class_score_developmentInputReliability.csv) | Development input reliability. Fields include `dataset`, `family`, `masked_panels`, `finite_parent_reliability`. |
| [class_score_developmentLeadSensitivity.csv](class_score_developmentLeadSensitivity.csv) | Development lead sensitivity. Fields include `dataset`, `evaluation`, `best`, `runner_up`. |
| [class_score_developmentMetrics.csv](class_score_developmentMetrics.csv) | Development metrics. Fields include `dataset`, `evaluation`, `task`, `family`. |
| [class_score_developmentOwnPanels.csv](class_score_developmentOwnPanels.csv) | Development own panels. Fields include `dataset`, `evaluation`, `task`, `family`. |
| [class_score_developmentPairErrors.csv.gz](class_score_developmentPairErrors.csv.gz) | Development pair errors. Fields include `target_a`, `target_b`, `development_fold`, `addition`. |
| [class_score_developmentPanelErrors.csv](class_score_developmentPanelErrors.csv) | Development panel errors. Fields include `family`, `panel_id`, `addition_mae`, `calibrated_sum_mae`. |
| [class_score_developmentRankedFamilies.csv](class_score_developmentRankedFamilies.csv) | Development ranked families. Fields include `dataset`, `evaluation`, `ensemble_rank`, `family`. |
| [class_score_historicalLeadSensitivity.csv](class_score_historicalLeadSensitivity.csv) | Historical lead sensitivity. Fields include `dataset`, `evaluation`, `best`, `runner_up`. |
| [class_score_historicalMetrics.csv](class_score_historicalMetrics.csv) | Historical metrics. Fields include `dataset`, `evaluation`, `task`, `family`. |
| [class_score_historicalOwnPanels.csv](class_score_historicalOwnPanels.csv) | Historical own panels. Fields include `dataset`, `evaluation`, `task`, `family`. |
| [class_score_historicalPairErrors.csv.gz](class_score_historicalPairErrors.csv.gz) | Historical pair errors. Fields include `target_a`, `target_b`, `development_fold`, `addition`. |
| [class_score_historicalRankedFamilies.csv](class_score_historicalRankedFamilies.csv) | Historical ranked families. Fields include `dataset`, `evaluation`, `ensemble_rank`, `family`. |

## Figures

| Figure | Formats |
| --- | --- |
| Common family development | [PNG](class_score_figuresCommonFamilyDevelopment.png) · [SVG](class_score_figuresCommonFamilyDevelopment.svg) |
| Common family historical | [PNG](class_score_figuresCommonFamilyHistorical.png) · [SVG](class_score_figuresCommonFamilyHistorical.svg) |
