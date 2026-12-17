# Reciprocal-guide inputs

Arrange Wessels pair outcomes by guide order for the panel comparison.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/guide_input/README.md)

## Tables

| File | Description |
| --- | --- |
| [guide_input_assayRepeatability.csv](guide_input_assayRepeatability.csv) | Assay repeatability. Fields include `scenario`, `panel`, `program`, `score_index`. |
| [guide_input_cellAudit.csv](guide_input_cellAudit.csv) | Cell audit. Fields include `dataset`, `view`, `seed`, `half`. |
| [guide_input_fixedTruthAudit.csv](guide_input_fixedTruthAudit.csv) | Fixed truth audit. Fields include `pair_id`, `assignment`, `measured_half`, `measured_opposite_order`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [guide_input_wessels.npz](guide_input_wessels.npz) | Wessels. Arrays include `measured`, `n_cells`, `panels`, `scenarios`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [guide_input_measurement.json](guide_input_measurement.json) | Measurement. |
