# Cross-panel evaluation

Assess the gain from measuring a panel in the double perturbation.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/panel_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [panel_score_conditionalLinks.py](panel_score_conditionalLinks.py) | Summarize what each measured center contributes after the other measured score is included. |
| [panel_score_endpointGroups.py](panel_score_endpointGroups.py) | Assign each frozen shared RNA program to one descriptive biological group. |
| [panel_score_eventRecovery.py](panel_score_eventRecovery.py) | Call directional departures against other-fold size cutoffs and evaluate each physical orientation. |
| [panel_score_lossSummary.py](panel_score_lossSummary.py) | Report equal-pair errors and a paired percentile interval after averaging each pair's orientations. |
| [panel_score_package.py](panel_score_package.py) | Evaluate matched cross-panel forecasts using disjoint cell measurements. |
| [panel_score_pairedLosses.py](panel_score_pairedLosses.py) | Collapse reciprocal cell views before comparing models across gene pairs and hidden RNA programs. |
| [panel_score_parentSensitivity.py](panel_score_parentSensitivity.py) | Omit one perturbed parent from the primary test scores and recalculate the matched MAE gain. |
| [panel_score_plotConditionalLinks.py](panel_score_plotConditionalLinks.py) | Draw the prespecified predictive links from each measured readout to held-out RNA programs. |
| [panel_score_plotMeasuredGain.py](panel_score_plotMeasuredGain.py) | Plot held-out gain from the central assay for each hidden group, with gene-pair bootstrap intervals. |
| [panel_score_relationshipErrors.py](panel_score_relationshipErrors.py) | Compare predicted and measured hidden-program Spearman correlations across held-out pairs. |
| [panel_score_replayPrimary.py](panel_score_replayPrimary.py) | Rebuild primary forecasts using the original scalar ridge and ensemble routines with nested pair folds. |
| [panel_score_reviewCrossPanel.py](panel_score_reviewCrossPanel.py) | Review incremental forecasting value of a central assay scored on a separate half of each double. |
| [panel_score_sensitivityContrasts.py](panel_score_sensitivityContrasts.py) | Compare gains on the identical pairs across assay-depth, feature-ablation and guide checks. |
| [panel_score_validateViews.py](panel_score_validateViews.py) | Match each scored value with its intended opposite-half RNA and check donor, fold and pair boundaries. |
