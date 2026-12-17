# Graph-regularized forecasts

Compare the measured-panel prediction model with its no-graph and rewired-graph controls.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/panel_graph/README.md) · [Analysis notebooks](../../books/panel_graph/README.md)

## Tables

| File | Description |
| --- | --- |
| [panel_graph_normanCoefficients.csv.gz](panel_graph_normanCoefficients.csv.gz) | Norman coefficients. Fields include `dataset`, `outer_fold`, `input_half`, `graph`. |
| [panel_graph_normanEdges.csv.gz](panel_graph_normanEdges.csv.gz) | Norman edges. Fields include `outer_fold`, `graph`, `source`, `target`. |
| [panel_graph_normanPredictions.csv.gz](panel_graph_normanPredictions.csv.gz) | Norman predictions. Fields include `dataset`, `pair_id`, `development_fold`, `input_half`. |
| [panel_graph_normanRewiring.csv](panel_graph_normanRewiring.csv) | Norman rewiring. Fields include `omitted_folds`, `n_train`, `graph`, `seed`. |
| [panel_graph_normanTuning.csv](panel_graph_normanTuning.csv) | Norman tuning. Fields include `outer_fold`, `graph`, `strength`, `inner_ridge_mae`. |
| [panel_graph_wesselsCoefficients.csv.gz](panel_graph_wesselsCoefficients.csv.gz) | Wessels coefficients. Fields include `dataset`, `outer_fold`, `input_half`, `graph`. |
| [panel_graph_wesselsEdges.csv.gz](panel_graph_wesselsEdges.csv.gz) | Wessels edges. Fields include `outer_fold`, `graph`, `source`, `target`. |
| [panel_graph_wesselsPredictions.csv.gz](panel_graph_wesselsPredictions.csv.gz) | Wessels predictions. Fields include `dataset`, `pair_id`, `development_fold`, `input_half`. |
| [panel_graph_wesselsRewiring.csv](panel_graph_wesselsRewiring.csv) | Wessels rewiring. Fields include `omitted_folds`, `n_train`, `graph`, `seed`. |
| [panel_graph_wesselsTuning.csv](panel_graph_wesselsTuning.csv) | Wessels tuning. Fields include `outer_fold`, `graph`, `strength`, `inner_ridge_mae`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [panel_graph_normanReceipt.json](panel_graph_normanReceipt.json) | Norman receipt. Records the inputs, settings or checks saved for this calculation. |
| [panel_graph_wesselsReceipt.json](panel_graph_wesselsReceipt.json) | Wessels receipt. Records the inputs, settings or checks saved for this calculation. |
