# Graph-regularized forecasts

Compare the measured-panel prediction model with its no-graph and rewired-graph controls.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/panel_graph/README.md) · [Analysis notebooks](../../books/panel_graph/README.md)

## Python modules

| File | Description |
| --- | --- |
| [panel_graph_fitGraph.py](panel_graph_fitGraph.py) | Fit signed graph-regularized measured-panel ridge and ensemble models on frozen pair folds. |
| [panel_graph_heldGraphs.py](panel_graph_heldGraphs.py) | Publish independent held predictions and fitted ensemble weights at the outer-training choice for each graph. |
| [panel_graph_innerEnsemble.py](panel_graph_innerEnsemble.py) | Refit the repeatability weights from the selected graph's inner held-out corrections and ten parent splits. |
| [panel_graph_innerScores.py](panel_graph_innerScores.py) | Sum absolute held-out standardized ridge errors across pairs and programs for every graph and strength. |
| [panel_graph_package.py](panel_graph_package.py) | Python package initializer. |
| [panel_graph_panelViews.py](panel_graph_panelViews.py) | Construct both fixed measured-panel orientations and the independent half residuals used for links. |
| [panel_graph_scopePaths.py](panel_graph_scopePaths.py) | Build graphs on the current training rows and fit both assay orientations along all regularization paths. |
| [panel_graph_slopesPath.py](panel_graph_slopesPath.py) | Eliminate nine private coefficients, solve the signed graph system for two shared inputs, then back-substitute. |
| [panel_graph_verifyNoGraph.py](panel_graph_verifyNoGraph.py) | Match every no-graph ridge and ensemble forecast and all hidden outcomes to the original primary run. |
