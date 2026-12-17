# Does E2F + G2/M retain its advantage across reciprocal Wessels guides?

**Yes, on average over these 86 gene pairs.** With the repeatability-penalized ensemble, E2F + G2/M lowered error relative to the original glycolysis + G1/S panel by **0.01715** in mixed-guide cells and **0.00748** across opposite guide orders. Both paired 95% intervals were above zero. The point estimates suggest a smaller advantage across guide orders, although the primary interval for that change narrowly included zero.

## What was compared?

For the same two targeted genes A and B, Wessels used one array with A’s first guide and B’s second, and a reciprocal array with B’s first guide and A’s second. Guide identity and position therefore change together. This is a technical replication of a knockdown combination. [Wessels et al., Figure 4a](https://pmc.ncbi.nlm.nih.gov/articles/PMC10030154/#F4) · [Source data and count audit](../assay_notes/assay_notes_wesselsCounts.md)

Both designs used the 86 THP-1 pairs with at least 30 cells in each arrangement, 20,592 double-perturbation cells and 141 D controls. The five original pair folds contained 18, 15, 17, 21 and 15 pairs. For each held-out combination we supplied either the parental RNA alone, or the same parent features plus two scores from a 13-gene panel. We evaluated all models on the **same 30 hidden RNA programs**, with identical outcome values across competing panels within each comparison. Each pair's predictions came from training folds excluding that pair. [Frozen protocol](model_plans_reciprocalPanelProtocol.md) · [Marker definitions](../../stats/assay_input/assay_input_assayMarkers.csv) · [Measurement audit](../../stats/guide_input/guide_input_measurement.json)

- **Mixed orders:** Both input and scoring populations contained both guide arrangements. The cells and control references used for the input were disjoint from those used to score predictions. We reversed the cell halves and refitted.
- **Opposite orders:** We measured a panel in cells carrying one array and scored predictions in cells carrying the reciprocal array. We evaluated both directions and exchanged the two control-reference assignments. Each gene pair received equal weight regardless of cell count or number of measurements.
- **Identical hidden cells:** A separate comparison used precisely the same scoring cells and the same number of measured cells when switching the input from a balanced mixture to the opposite guide alone. This addresses the change in scoring populations between the two registered designs.

## Prediction on the registered RNA outcomes

| Model | Guide design | Parent-only MAE | Glycolysis + G1/S MAE | E2F + G2/M MAE | E2F advantage over original (95% interval) |
|---|---|---:|---:|---:|---:|
| Penalized ensemble | Mixed | 0.45615 | 0.42796 | 0.41081 | 0.01715 [0.00816, 0.02715] |
| Penalized ensemble | Opposite | 0.51493 | 0.50875 | 0.50127 | 0.00748 [0.00056, 0.01408] |
| Ridge | Mixed | 0.45509 | 0.42719 | 0.40970 | 0.01750 [0.00854, 0.02765] |
| Ridge | Opposite | 0.51326 | 0.50755 | 0.50012 | 0.00742 [0.00050, 0.01415] |

MAE is the mean absolute RNA prediction error after dividing each hidden program’s error by its frozen parent-single scale. Smaller values indicate more accurate predictions. Positive panel advantage means E2F + G2/M had smaller error than the original panel. Intervals come from 4,000 paired resamples of whole gene pairs after averaging the 30 programs and repeated views. The two rows for a given model have different scoring cells, so the change in panel advantage is more informative than the difference between their raw MAEs.

![Mixed and opposite guide orders, showing improvements over parents alone and over the original measured panel](../../stats/guide_score/guide_score_figuresWesselsGuidePanels.png)

With mixed orders, E2F + G2/M reduced ensemble error by **9.94%** relative to parent singles alone and the original panel reduced it by **6.18%**. Across opposite guides, the reductions were **2.65%** and **1.20%**. The E2F panel's own reduction across opposite guides was 0.01366 [0.00256, 0.02471]. Its *advantage over the original panel* dropped by 0.00967 between designs [−0.00005, 0.01963]. The latter is a separate test. [Vector figure](../../stats/guide_score/guide_score_figuresWesselsGuidePanels.svg) · [Panel scores for both models](../../stats/guide_score/guide_score_scores.csv) · [Direct paired contrasts](../../stats/guide_score/guide_score_contrasts.csv)

**Both physical directions favored E2F on average.** The ensemble advantage was 0.0038 [−0.0065, 0.0141] reading order 1 and predicting order 2, and 0.0112 [0.0022, 0.0200] reading order 2 and predicting order 1. It improved 48 of 86 pairs after pooling the two directions. The six group estimates also favored E2F across opposite guides. The largest estimate was for stress response, 0.0146. Group intervals are descriptive and were not adjusted for testing several groups. [Physical directions](../../stats/guide_score/guide_score_guideDirections.csv) · [Group contrasts](../../stats/guide_score/guide_score_allContrasts.csv) · [Leaving one parent out of the evaluation](../../stats/guide_score/guide_score_parentOmission.csv)

## Same hidden cells and equal input depth

We reserved one cell half of one guide order as the hidden truth. From the disjoint input half we selected either a balanced 50:50 mix of the two guide orders or strictly the opposite guide. Both input groups had exactly the same number of cells for that pair. Selection used barcode hashes independent of RNA. Across pair, direction and reference combinations, the median input was 42 cells and the median scoring population was 47 cells. These reduced-depth measurements are a separate sensitivity test. [Per-pair depths and barcode hashes](../../stats/guide_input/guide_input_fixedTruthAudit.csv)

| Measured cells | Parent-only MAE | Original ensemble MAE | E2F ensemble MAE | E2F advantage (95% interval) |
|---|---:|---:|---:|---:|
| Balanced mixture | 0.76063 | 0.75705 | 0.73377 | 0.02328 [0.01303, 0.03427] |
| Opposite guide only | 0.76063 | 0.76374 | 0.75296 | 0.01078 [0.00277, 0.01899] |

Holding the hidden RNA and input depth identical, the E2F-versus-original advantage declined by **0.01250** [0.00367, 0.02162] when the input came entirely from the opposite guide. This supports sensitivity to guide composition at matched depth. It leaves the relative contributions of guide identity, construct position and cellular response unresolved. At this depth the E2F advantage over parents alone under opposite guides was 0.00767 [−0.00263, 0.01808], so its head-to-head lead is better supported than its incremental value over parents alone. [All fixed-truth and matched-parent comparisons](../../stats/guide_score/guide_score_allScores.csv)

## What the result supports

E2F and G2/M RNA carry some predictive information shared across technical implementations of the same gene knockdown. Agreement in the E2F score across pairs fell from Spearman 0.912 between mixed cell halves to 0.659–0.667 across reciprocal arrays. Agreement in G2/M fell from 0.744 to 0.535–0.536. Both original scores also became less repeatable across arrays. Lower repeatability is consistent with the smaller gains, but these data do not establish why the arrays differ. [Measured-score repeatability](../../stats/guide_input/guide_input_assayRepeatability.csv)

The choice of the E2F panel followed an earlier comparison on this screen, and this 86-pair cohort is a subset of that development cohort. The intervals condition on the fitted development predictions. Parent genes and controls are reused across pairs. When we also supplied the E2F panel’s own parental features to both arms, measuring E2F added only 1.07% across opposite guides (0.0054 standardized error, interval −0.0030 to 0.0135). The evidence favors E2F over the original panel under the common information budget. The value of an additional assay depends on what parental RNA has already been measured. [Seven-panel selection](model_plans_panelRotationResults.md) · [All input controls](../../stats/guide_score/guide_score_allScores.csv)

The CPU notebook refits both models and recreates the plot and score tables. The raw-input and prediction audits recovered the archived original-panel and parent-only results to within 5 × 10⁻¹² native RNA units. Joung remained sealed. [Run All notebook](../../books/panel_graph/panel_graph_wesselsReciprocalPanels.ipynb) · [Model receipt](../../stats/guide_model/guide_model_receipt.json)
