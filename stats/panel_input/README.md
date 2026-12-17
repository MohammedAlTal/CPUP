# Cross-panel inputs

Pair the observed program measurements with outcomes scored in separate cells.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/panel_input/README.md)

## Tables

| File | Description |
| --- | --- |
| [panel_input_markerDesign.csv](panel_input_markerDesign.csv) | Marker design. Fields include `program_id`, `stable_gene_id`, `norman_symbol`, `wessels_symbol`. |
| [panel_input_normanPartitions.csv](panel_input_normanPartitions.csv) | Norman partitions. Fields include `dataset`, `view`, `seed`, `half`. |
| [panel_input_wesselsPartitions.csv](panel_input_wesselsPartitions.csv) | Wessels partitions. Fields include `dataset`, `view`, `seed`, `half`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [panel_input_norman.npz](panel_input_norman.npz) | Norman. Arrays include `targets`, `target_a`, `target_b`, `folds`. |
| [panel_input_wessels.npz](panel_input_wessels.npz) | Wessels. Arrays include `targets`, `target_a`, `target_b`, `folds`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [panel_input_normanReceipt.json](panel_input_normanReceipt.json) | Norman receipt. Records the inputs, settings or checks saved for this calculation. |
| [panel_input_wesselsReceipt.json](panel_input_wesselsReceipt.json) | Wessels receipt. Records the inputs, settings or checks saved for this calculation. |
