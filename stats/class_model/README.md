# Models for the five panel families

Compare ridge, the repeatability-weighted ensemble and reference models across families.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/class_model/README.md)

## Tables

| File | Description |
| --- | --- |
| [class_model_normanDevelopmentCommon.csv.gz](class_model_normanDevelopmentCommon.csv.gz) | Norman development common. Fields include `target_a`, `target_b`, `panel_id`, `scale`. |
| [class_model_normanDevelopmentOwn.csv.gz](class_model_normanDevelopmentOwn.csv.gz) | Norman development own. Fields include `target_a`, `target_b`, `panel_id`, `scale`. |
| [class_model_normanFrozenCommon.csv.gz](class_model_normanFrozenCommon.csv.gz) | Norman frozen common. Fields include `target_a`, `target_b`, `panel_id`, `scale`. |
| [class_model_normanFrozenOwn.csv.gz](class_model_normanFrozenOwn.csv.gz) | Norman frozen own. Fields include `target_a`, `target_b`, `panel_id`, `scale`. |
| [class_model_normanHistoricalCommon.csv.gz](class_model_normanHistoricalCommon.csv.gz) | Norman historical common. Fields include `target_a`, `target_b`, `panel_id`, `scale`. |
| [class_model_normanHistoricalOwn.csv.gz](class_model_normanHistoricalOwn.csv.gz) | Norman historical own. Fields include `target_a`, `target_b`, `panel_id`, `scale`. |
| [class_model_normanModelFits.csv.gz](class_model_normanModelFits.csv.gz) | Norman model fits. Fields include `sum_r2`, `sum_qr`, `sum_q2`, `sum_half_addition_diff2`. |
| [class_model_wesselsDevelopmentCommon.csv.gz](class_model_wesselsDevelopmentCommon.csv.gz) | Wessels development common. Fields include `target_a`, `target_b`, `panel_id`, `scale`. |
| [class_model_wesselsDevelopmentOwn.csv.gz](class_model_wesselsDevelopmentOwn.csv.gz) | Wessels development own. Fields include `target_a`, `target_b`, `panel_id`, `scale`. |
| [class_model_wesselsModelFits.csv.gz](class_model_wesselsModelFits.csv.gz) | Wessels model fits. Fields include `sum_r2`, `sum_qr`, `sum_q2`, `sum_half_addition_diff2`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [class_model_normanTrainingProjections.npz](class_model_normanTrainingProjections.npz) | Norman training projections. Arrays include `A_manual__panel_ids`, `A_manual__omit_1_2__panel_center`, `A_manual__omit_1_2__panel_sd`, `A_manual__omit_1_2__loadings`. |
| [class_model_wesselsTrainingProjections.npz](class_model_wesselsTrainingProjections.npz) | Wessels training projections. Arrays include `A_manual__panel_ids`, `A_manual__omit_1_2__panel_center`, `A_manual__omit_1_2__panel_sd`, `A_manual__omit_1_2__loadings`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [class_model_normanFitReceipt.json](class_model_normanFitReceipt.json) | Norman fit receipt. Records the inputs, settings or checks saved for this calculation. |
| [class_model_normanHistoricalEvaluation.json](class_model_normanHistoricalEvaluation.json) | Norman historical evaluation. |
| [class_model_wesselsFitReceipt.json](class_model_wesselsFitReceipt.json) | Wessels fit receipt. Records the inputs, settings or checks saved for this calculation. |
