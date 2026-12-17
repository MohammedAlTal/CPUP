# Do links between hidden programs improve prediction?

**The measured-panel model should remain the forecasting baseline.** Coupling the 30 hidden programs by their RNA associations yielded slightly higher error in Norman. It yielded slightly lower error in Wessels, where graphs with randomized endpoints performed equally well or better on average. Neither screen showed a clear improvement over both controls.

## Same cells, assay budget and models

We supplied the same glycolysis and G1/S RNA scores from one half of a double and predicted the same 30 hidden program scores in the other half. We swapped halves and kept complete gene pairs together in the original five folds. Norman used 104 K562 activation pairs and Wessels used 136 THP-1 knockdown pairs. Both screens used their own model fits. Each single-response baseline, measured input, outcome, control partition and feature scale matched the prior experiment. [Measurement experiment](model_plans_crossPanelResults.md) · [Graph protocol frozen before fitting](model_plans_crossPanelGraphProtocol.md)

The graph connected hidden programs when their departures from addition covaried across training pairs in separate cell halves. Programs that shared a retained marker could not be linked. A positive link encouraged two hidden programs to assign similar regression weights to a measured central score. A negative link encouraged opposite weights. Only the two measured-score coefficients were coupled. The model retained all nine parent-feature coefficients and the original addition and ridge terms. Structured regression on related outcomes has published precedents. Here we specifically tested the value of a squared, signed penalty on the measured RNA slopes under an explicit assay budget. [Kim, Sohn and Xing](https://doi.org/10.1093/bioinformatics/btp218)

For every inner and outer training set we learned new edges and generated 20 rewirings. Each rewiring matched every program’s counts of positive and negative partners, preserved the signed weight distribution, and respected marker exclusions. Inner folds picked a strength from 0, 0.01, 0.1, 1 and 10 separately for the real graph and each rewiring. Ridge selected strength, then the repeatability-penalized ensemble refitted its mixing weights within training. Both screens chose nonzero strength in all five outer folds. Median outer rewiring replaced 76% of node pairs in Norman and 80% in Wessels. [Norman tuning](../../stats/panel_graph/panel_graph_normanTuning.csv) · [Wessels tuning](../../stats/panel_graph/panel_graph_wesselsTuning.csv) · [Outer-graph checks](../../stats/graph_check/graph_check_outerRewiringAudit.csv)

## Held-out prediction errors

| Screen | Model | No graph | Learned graph | Rewired graphs¹ | Gain over no graph, 95% interval | Gain over rewiring, 95% interval |
|---|---|---:|---:|---:|---|---|
| Norman | Ridge | 0.67236 | 0.67310 | 0.67361 | −0.00074 [−0.00322, 0.00164] | 0.00051 [−0.00116, 0.00223] |
| Norman | Ensemble | 0.66359 | 0.66529 | 0.66537 | −0.00170 [−0.00341, −0.00004] | 0.00007 [−0.00104, 0.00120] |
| Wessels | Ridge | 0.46696 | 0.46650 | 0.46621 | 0.00046 [−0.00105, 0.00194] | −0.00028 [−0.00100, 0.00041] |
| Wessels | Ensemble | 0.46773 | 0.46709 | 0.46673 | 0.00064 [−0.00085, 0.00210] | −0.00036 [−0.00107, 0.00034] |

¹ The control is the mean error across 20 separately tuned rewirings. We computed each graph's error before averaging. The unit is absolute RNA prediction error divided by each program’s single-response scale. Smaller is better. Positive gain means the learned graph reduced error.

![Paired changes in error for ridge and the ensemble against both controls](../../stats/graph_check/graph_check_figuresGraphComparison.png)

*Both comparisons average all 30 programs and both cell orientations within each gene pair. Whiskers give percentile intervals from 4,000 resamples of whole pairs. The intervals condition on the fitted development predictions. Related pairs can share a parent and the folds overlap in training.* [Vector chart](../../stats/graph_check/graph_check_figuresGraphComparison.svg) · [All contrasts](../../stats/graph_check/graph_check_comparisons.csv) · [Each rewiring](../../stats/graph_check/graph_check_modelScores.csv) · [Leaving out each parent from evaluation](../../stats/graph_check/graph_check_parentOmission.csv) · [Group results](../../stats/graph_check/graph_check_programGroups.csv)

The Norman ensemble's error increased by 0.26% relative to the no-graph model, with a paired interval narrowly on the side of harm. In Wessels the 0.14% ensemble improvement over no graph had an interval spanning zero, and 17 of the 20 individual rewirings had lower error than the learned graph. Learning a nonzero penalty from training folds established that those folds favored smoothing. Its value on unseen combinations was small.

We also asked whether the forecast preserved the full pattern of relationships among the 30 hidden programs. For the ensemble, adding the graph raised mean absolute correlation error over 435 program pairs from 0.1058 to 0.1071 in Norman and from 0.1026 to 0.1067 in Wessels. Correlation error on departures from addition also rose in both. These results support retaining the no-graph model for that task as well. [All correlation errors](../../stats/graph_check/graph_check_relationships.csv)

## What the fitted links did recover

On an exploratory check after the primary fit, the sign of a training link recurred on **both** crossed RNA measurements of its held-out fold for 177/247 Norman edge–fold observations (72%) and 193/225 in Wessels (86%). The matched rewires achieved 63% and 54%, respectively. These are descriptive comparisons. Links can recur across folds, and rewires reuse endpoints. A link that describes which residuals vary together does not necessarily tell us how much weight each program should give a measured glycolysis or G1/S score. [Held-fold sign counts](../../stats/graph_check/graph_check_heldSignCheck.csv) · [Individual held-fold correlations](../../stats/graph_check/graph_check_heldRealEdges.csv)

**One negative association stood out across the two screens.** Nucleolar ribosome biogenesis and lysosome/V-ATPase moved in opposite directions relative to their additive expectations. Of the 29 Norman and 32 Wessels links occurring with the same sign in at least four training folds, this was the only link shared at that threshold. Both crossed correlations were also negative on held-out pairs in each of its four selected folds per screen. The observation concerns RNA programs across perturbations. Establishing inhibition or a mechanism would require an independent experiment. These thresholds and marker rules differ from the earlier knockdown replication study. [Full consensus table](../../stats/graph_check/graph_check_graphConsensus.csv) · [Network maps and project status](model_plans_crossPanelNetworkMap.md)

## Reproduce

The CPU notebook reconstructs all models, tables and figures from the registered Norman and Wessels data. Independent checks reproduced the prior no-graph forecasts within 5 × 10⁻¹² native RNA units, verified the solver against the full joint regression system, and changed held-out hidden RNA in one fold per screen without changing those pairs’ forecasts, edges, weights or selected strengths. The 27 historical Norman outcomes were excluded. Joung remained sealed. [Run All notebook](../../books/panel_graph/panel_graph_crossPanelGraphs.ipynb) · [Norman run record](../../stats/panel_graph/panel_graph_normanReceipt.json) · [Wessels run record](../../stats/panel_graph/panel_graph_wesselsReceipt.json)
