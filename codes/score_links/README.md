# Program correlations

Estimate associations between RNA-based program scores.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/score_links/README.md) · [Analysis notebooks](../../books/score_links/README.md)

## Python modules

| File | Description |
| --- | --- |
| [score_links_edgeStabilityCli.py](score_links_edgeStabilityCli.py) | Check the frozen target shifts and export the six paired edge comparisons. |
| [score_links_edgeStabilityEstimates.py](score_links_edgeStabilityEstimates.py) | Use one common target sample for every method, RNA half and program in a bootstrap draw. |
| [score_links_edgeStabilityFigure.py](score_links_edgeStabilityFigure.py) | Align each measured RNA association with both paired readout differences and their intervals. |
| [score_links_edgeStabilityMetrics.py](score_links_edgeStabilityMetrics.py) | Re-rank resampled targets and compute marginal, conditional and cross-half correlations. |
| [score_links_fitGraphForecasts.py](score_links_fitGraphForecasts.py) | Nest graph construction and penalty selection within each pair fold and parent holdout. |
| [score_links_graphAnalysis.py](score_links_graphAnalysis.py) | Check the frozen cohort, refit graph and control models, and publish their comparisons. |
| [score_links_graphCli.py](score_links_graphCli.py) | Run the nested Norman graph comparison from the frozen development tables on CPU. |
| [score_links_graphErrors.py](score_links_graphErrors.py) | Compare paired losses, averaging random-neighbor errors before resampling complete pairs. |
| [score_links_graphExampleCells.py](score_links_graphExampleCells.py) | Extract the previously illustrated DUSP9 and SNAI1 conditions and both reference pools. |
| [score_links_graphExplorer.py](score_links_graphExplorer.py) | Bundle measured and estimated edges for offline comparison on two separate cohorts. |
| [score_links_graphFoldPaths.py](score_links_graphFoldPaths.py) | Relearn four neighborhoods and return each ridge path on the current training subset. |
| [score_links_graphNeighbors.py](score_links_graphNeighbors.py) | Rank training doubles and count the strongest neighbors across paired cell resamples. |
| [score_links_graphRandomMaps.py](score_links_graphRandomMaps.py) | Enumerate the 81 maps of one independent neighbor per output and score each directly. |
| [score_links_graphRelationships.py](score_links_graphRelationships.py) | Rank each paired sample and average random correlations and their absolute errors separately. |
| [score_links_graphTuningSensitivity.py](score_links_graphTuningSensitivity.py) | Separate neighbor choice from tuning by replaying every penalty and pre-tuned candidate. |
| [score_links_markerProgramCorrelations.py](score_links_markerProgramCorrelations.py) | Correlate individual descriptive marker shifts with primary scores across matched single targets. |
| [score_links_programGraphAnalysis.py](score_links_programGraphAnalysis.py) | Verify the single-response inputs and draw one correlation view for each reviewed panel. |
| [score_links_programGraphCli.py](score_links_programGraphCli.py) | Draw each K562 program view from the published single-response tables. |
| [score_links_targetRankCorrelation.py](score_links_targetRankCorrelation.py) | Compute Pearson correlation of average ranks over observed pairs and flag undefined comparisons. |
