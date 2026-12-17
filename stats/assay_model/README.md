# Models with rotating measured panels

Fit hidden-program predictions for each choice of measured panel.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/assay_model/README.md)

## Tables

| File | Description |
| --- | --- |
| [assay_model_normanInnerLosses.csv](assay_model_normanInnerLosses.csv) | Norman inner losses. Fields include `dataset`, `outer_fold`, `assay`, `endpoint_group`. |
| [assay_model_normanPredictions.csv.gz](assay_model_normanPredictions.csv.gz) | Norman predictions. Fields include `dataset`, `assay`, `pair_id`, `development_fold`. |
| [assay_model_normanRank.csv](assay_model_normanRank.csv) | Norman rank. Fields include `dataset`, `outer_fold`, `assay`, `rank1_mae`. |
| [assay_model_normanSelection.csv](assay_model_normanSelection.csv) | Norman selection. Fields include `dataset`, `outer_fold`, `chosen_assay`, `endpoint_group`. |
| [assay_model_wesselsInnerLosses.csv](assay_model_wesselsInnerLosses.csv) | Wessels inner losses. Fields include `dataset`, `outer_fold`, `assay`, `endpoint_group`. |
| [assay_model_wesselsPredictions.csv.gz](assay_model_wesselsPredictions.csv.gz) | Wessels predictions. Fields include `dataset`, `assay`, `pair_id`, `development_fold`. |
| [assay_model_wesselsRank.csv](assay_model_wesselsRank.csv) | Wessels rank. Fields include `dataset`, `outer_fold`, `assay`, `rank1_mae`. |
| [assay_model_wesselsSelection.csv](assay_model_wesselsSelection.csv) | Wessels selection. Fields include `dataset`, `outer_fold`, `chosen_assay`, `endpoint_group`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [assay_model_normanReceipt.json](assay_model_normanReceipt.json) | Norman receipt. Records the inputs, settings or checks saved for this calculation. |
| [assay_model_wesselsReceipt.json](assay_model_wesselsReceipt.json) | Wessels receipt. Records the inputs, settings or checks saved for this calculation. |
