# Inputs for rotating measured panels

Hold the marker and cell budgets fixed while rotating the measured panel.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/assay_input/README.md)

## Tables

| File | Description |
| --- | --- |
| [assay_input_assayMarkers.csv](assay_input_assayMarkers.csv) | Assay markers. Fields include `panel`, `score_index`, `source`, `program`. |
| [assay_input_assayRepeatability.csv](assay_input_assayRepeatability.csv) | Assay repeatability. Fields include `dataset`, `panel`, `score_index`, `program`. |
| [assay_input_normanCellAudit.csv](assay_input_normanCellAudit.csv) | Norman cell audit. Fields include `dataset`, `view`, `seed`, `half`. |
| [assay_input_wesselsCellAudit.csv](assay_input_wesselsCellAudit.csv) | Wessels cell audit. Fields include `dataset`, `view`, `seed`, `half`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [assay_input_norman.npz](assay_input_norman.npz) | Norman. Arrays include `pair_ids`, `targets`, `target_a`, `target_b`. |
| [assay_input_wessels.npz](assay_input_wessels.npz) | Wessels. Arrays include `pair_ids`, `targets`, `target_a`, `target_b`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [assay_input_measurementAudit.json](assay_input_measurementAudit.json) | Measurement audit. Records the inputs, settings or checks saved for this calculation. |
| [assay_input_normanReceipt.json](assay_input_normanReceipt.json) | Norman receipt. Records the inputs, settings or checks saved for this calculation. |
| [assay_input_wesselsReceipt.json](assay_input_wesselsReceipt.json) | Wessels receipt. Records the inputs, settings or checks saved for this calculation. |
