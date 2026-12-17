# Cross-screen transfer

Train on one screen and predict on the other for the common hidden programs.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/trans_model/README.md)

## Tables

| File | Description |
| --- | --- |
| [trans_model_normanToWesselsPredictions.csv.gz](trans_model_normanToWesselsPredictions.csv.gz) | Norman to Wessels predictions. Fields include `source`, `destination`, `input_half`, `truth_half`. |
| [trans_model_normanToWesselsSourceOof.csv.gz](trans_model_normanToWesselsSourceOof.csv.gz) | Norman to Wessels source oof. Fields include `source`, `destination`, `input_half`, `truth_half`. |
| [trans_model_normanToWesselsSourceParameters.csv.gz](trans_model_normanToWesselsSourceParameters.csv.gz) | Norman to Wessels source parameters. Fields include `sum_r2`, `sum_qr`, `sum_q2`, `sum_half_addition_diff2`. |
| [trans_model_targetIdentities.csv](trans_model_targetIdentities.csv) | Target identities. Fields include `screen`, `target`, `resolved_symbol`, `stable_gene_id`. |
| [trans_model_wesselsToNormanPredictions.csv.gz](trans_model_wesselsToNormanPredictions.csv.gz) | Wessels to Norman predictions. Fields include `source`, `destination`, `input_half`, `truth_half`. |
| [trans_model_wesselsToNormanSourceOof.csv.gz](trans_model_wesselsToNormanSourceOof.csv.gz) | Wessels to Norman source oof. Fields include `source`, `destination`, `input_half`, `truth_half`. |
| [trans_model_wesselsToNormanSourceParameters.csv.gz](trans_model_wesselsToNormanSourceParameters.csv.gz) | Wessels to Norman source parameters. Fields include `sum_r2`, `sum_qr`, `sum_q2`, `sum_half_addition_diff2`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [trans_model_normanToWesselsReceipt.json](trans_model_normanToWesselsReceipt.json) | Norman to Wessels receipt. Records the inputs, settings or checks saved for this calculation. |
| [trans_model_wesselsToNormanReceipt.json](trans_model_wesselsToNormanReceipt.json) | Wessels to Norman receipt. Records the inputs, settings or checks saved for this calculation. |
