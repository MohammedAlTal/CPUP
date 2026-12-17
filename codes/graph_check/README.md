# Graph model evaluation

Compare measured graphs with rewired and no-graph controls on matched outcomes.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/graph_check/README.md)

## Python modules

| File | Description |
| --- | --- |
| [graph_check_graphConsensus.py](graph_check_graphConsensus.py) | Check outer signed-degree, weight and marker constraints, then count occurrences of each real link. |
| [graph_check_graphRelationships.py](graph_check_graphRelationships.py) | Score predicted Spearman correlations on all 435 hidden-program pairs and both disjoint-cell orientations. |
| [graph_check_heldLinkSigns.py](graph_check_heldLinkSigns.py) | Check training edge signs on omitted combinations in both crossed cell views, without refitting. |
| [graph_check_package.py](graph_check_package.py) | Python package initializer. |
| [graph_check_reviewGraph.py](graph_check_reviewGraph.py) | Review matched real, missing and rewired hidden-program graphs on the two registered RNA screens. |
| [graph_check_reviewPredictions.py](graph_check_reviewPredictions.py) | Match all graph forecasts to the frozen assay, raw RNA, scales, folds and independent forecasts. |
| [graph_check_summarizeGraphLosses.py](graph_check_summarizeGraphLosses.py) | Compare equal-pair held-out losses, averaging the twenty rewiring losses within each pair first. |
