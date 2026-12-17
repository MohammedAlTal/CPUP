# Which measured RNA panel predicts each group?

**The most informative panel depended on the screen and the outcome.** In Norman, MYC + mTORC1 gave the lowest ensemble error for four of the six biological groups. In Wessels, E2F + G2/M led four groups. Glycolysis + G1/S led the other two groups in each screen. None of the twelve observed leaders was distinguishable from every other panel in its group using simultaneous 95% intervals.

## Matched experiment

Each of seven assays supplied two RNA scores from **13 genes (9 + 4)** measured in one half of a double perturbation. We predicted the same **30 hidden programs** from different cells with the same perturbation and repeated the fit in reverse. All assays used the same cells, lane-matched controls, folds and nine parent-single features. Each gene pair was held out of model fitting. Norman included 104 K562 double activations and Wessels included 136 THP-1 double knockdowns. We fitted the screens separately.

The reference was our original glycolysis + G1/S assay. We chose six alternatives from the Hallmark gene sets using only annotations and detection in control cells. The 91 measured genes were distinct across the seven assays. None overlapped the 736 distinct genes used in the 30 hidden scores. Thus we could preserve the original RNA outcome values, including outcomes related to a candidate by biology. These small signatures measure transcript shifts, with whole-library RNA available for normalization. For example, a higher MYC-target RNA score is an expression observation, and mTORC1 kinase activity would require a different assay. [Frozen protocol](model_plans_panelRotationProtocol.md) · [All 91 markers and source signatures](../../stats/assay_input/assay_input_assayMarkers.csv) · [Cell and marker audit](../../stats/assay_input/assay_input_measurementAudit.json) · [Hallmark collection](https://pubmed.ncbi.nlm.nih.gov/26771021/)

## Which assay gave the lowest observed error?

![Percent change in held-out ensemble error across all seven measured panels, six hidden groups and both screens](../../stats/assay_score/assay_score_figuresPanelGroupHeatmap.png)

*Each cell shows the percentage reduction in standardized mean absolute error compared with the same parent-only ensemble. Positive values mean a more accurate forecast. A border marks the lowest observed error in a column. The two screens share one color scale. Group estimates give equal weight to each program in the group and average both cell orientations before averaging gene pairs.* [Vector heatmap](../../stats/assay_score/assay_score_figuresPanelGroupHeatmap.svg) · [Ridge and ensemble scores, ranks and intervals](../../stats/assay_score/assay_score_assayGroupGains.csv)

| Hidden RNA group | Norman leader | Gain | Wessels leader | Gain |
|---|---|---:|---|---:|
| Cell cycle and DNA repair | Glycolysis + G1/S | 2.7% | E2F + G2/M | 11.2% |
| Respiration and mitochondria | Glycolysis + G1/S | 6.6% | E2F + G2/M | 3.3% |
| Metabolism | MYC + mTORC1 | 4.0% | E2F + G2/M | 9.9% |
| RNA and translation | MYC + mTORC1 | 8.7% | E2F + G2/M | 7.0% |
| Stress response | MYC + mTORC1 | 1.2% | Glycolysis + G1/S | 3.3% |
| Degradation | MYC + mTORC1 | 9.3% | Glycolysis + G1/S | 7.6% |

In Norman the growth-related readouts carried information about RNA processing, translation and degradation. The stress ranking was especially tentative. Its top estimate was only 1.2%, and training alone selected the apparent leader in zero of five folds for that group. In Wessels the cell-cycle assay predicted changes outside the measured signature, including metabolism. For that group, E2F + G2/M and MYC + mTORC1 were separated by only 0.0002 standardized error. A shared shift in growth or cell state is one possible explanation for coordinated RNA responses. The measured signatures and held-out forecasts do not identify a regulatory mechanism. [All leaders, runner-up margins and fold-selection counts](../../stats/assay_score/assay_score_groupLeaders.csv) · [Simultaneous intervals for all 21 contrasts per group](../../stats/assay_score/assay_score_pairwiseAssays.csv)

## Can we choose one assay before seeing the new pair?

For each outer fold we selected the lowest-error assay using only the other four folds. Ensemble weights for these inner predictions were themselves estimated without the inner evaluation pairs. We then used the selected panel to predict all 30 scores in the outer fold. This is the budget-respecting result when one panel must serve every hidden group on a new double.

| Ensemble across all 30 programs | Parent singles alone | Always original | Training-selected panel | Gain over singles | Gain over original |
|---|---:|---:|---:|---:|---:|
| Norman | 0.69086 | 0.66359 | 0.66437 | 3.83% | −0.12% |
| Wessels | 0.49708 | 0.46773 | 0.46014 | 7.43% | 1.62% |

Norman chose E2F + G2/M once, the original twice and MYC + mTORC1 twice. Reading the selected panel improved standardized error over parents alone by 0.0265 (95% paired interval 0.0099 to 0.0440). Across all pairs MYC + mTORC1 ranked first, only 0.00036 ahead of the original. Ridge ranked the original first overall. The results support retaining the original as a practical Norman reference.

Wessels chose E2F + G2/M in all five folds for both models. Its ensemble gain over parents alone was 0.0369 (0.0256 to 0.0483). The gain over always using the original panel was 0.0076 (−0.0007 to 0.0162). These findings nominated E2F + G2/M for the subsequent 86-pair technical replication. [Reciprocal-guide comparison](model_plans_reciprocalPanelResults.md) In an exploratory comparison, choosing separately for a group's needs did not clearly improve its forecast over choosing once for all 30 outputs. Each comparison allowed one panel for that prediction. Combining several groups’ preferred panels in one sample could exceed the marker budget. [Training-selected forecasts against all controls](../../stats/assay_score/assay_score_trainingSelectedForecasts.csv) · [Norman choices](../../stats/assay_model/assay_model_normanSelection.csv) · [Wessels choices](../../stats/assay_model/assay_model_wesselsSelection.csv)

## What could change the ranking?

- **Parental information.** We gave both competing models each candidate’s own parent-single scores in addition to the original parent features. In Wessels this reduced the incremental gain from measuring E2F + G2/M to 4.88%. Its measured model still had the lowest absolute error (0.45922). The original panel gave a larger incremental gain (5.90%) from a weaker parent baseline. In Norman the original had the lowest absolute ensemble error in this sensitivity. [Parent-matched comparisons](../../stats/assay_score/assay_score_sensitivity.csv)
- **Sharing one response pattern.** For ridge we tested whether the two measured scores could enter predictions through a single shared linear combination across all hidden programs. Inner folds selected rank one in 8/35 Norman and 14/35 Wessels assay–fold fits. Compared with unrestricted ridge, choosing rank changed the all-program MAE by less than 0.002 for every assay in both screens. [Rank sensitivity](../../stats/assay_score/assay_score_sensitivity.csv) · [Norman rank choices](../../stats/assay_model/assay_model_normanRank.csv) · [Wessels rank choices](../../stats/assay_model/assay_model_wesselsRank.csv)
- **Measurement quality and validation.** Using the same cells and gene counts still leaves differences in panel reliability. Correlations between the two halves across pairs ranged from 0.58 to 0.91 in Norman and 0.51 to 0.88 in Wessels. The intervals condition on these development forecasts. Pairs can share genes, and the same cell lines and libraries contributed to both halves. The rotation does not establish transfer to different guide arrangements, other cell lines, or a physical targeted assay. [Per-score reliability](../../stats/assay_input/assay_input_assayRepeatability.csv) · [Earlier reciprocal-guide check](model_plans_crossPanelResults.md)

## Network figures and reproduction

The rotation networks draw one branch per observed group leader. Width shows the percentage reduction in error. Dashed branches flag other plausible panel choices under the simultaneous comparison. The heatmap retains all candidates, including those with higher error. The earlier 30-program maps now put measured-score links and signed hidden-program associations in separate rows and lay out each connected set of nodes independently. The same 18 displayed links per screen remain visible. [Norman rotation network](../../stats/assay_score/assay_score_figuresNormanPanelGroupNetwork.svg) · [Wessels rotation network](../../stats/assay_score/assay_score_figuresWesselsPanelGroupNetwork.svg) · [Redesigned 30-program maps](model_plans_crossPanelNetworkMap.md)

The CPU Run All notebook refits both screens from the frozen input matrices, generates all three rotation figures and checks their underlying tables. Rebuilding from raw RNA reproduced the original panel values exactly. Replaying the model recovered the original forecasts within 5 × 10⁻¹² native RNA units. The 27 historical Norman outcomes and Joung were excluded. [Run All notebook](../../books/panel_graph/panel_graph_rotatingPanels.ipynb) · [Forecast replay](../../stats/assay_score/assay_score_baselineReplay.csv)
