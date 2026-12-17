# Does co-response tell us which program will help a forecast?

**The strongest association picked a worse predictor than an average random choice.** On 104 Norman development pairs, the graph rule gave a standardized mean absolute error of 0.4694. The exact average over 81 fixed neighbor maps was 0.4546. Giving the predictor information from all four programs produced 0.4467 and the smallest discrepancy from the measured network. The 27 previously evaluated pairs stayed outside this experiment.

[Interactive networks](../../stats/graph_guide/README.md) · [CPU Run All notebook](../../books/score_links/score_links_normanGraph.ipynb) · [Protocol](../model_notes/model_notes_graphProtocol.md) · [Literature and novelty](../study_notes/study_notes_graphEvidence.md)

## Forecasts and networks

A pair is held out as a unit. For each program the model knows how both single activations changed that program. The graph rule also uses their effects on whichever other program had the strongest absolute Spearman correlation with the output across **training doubles**. Each fold relearns the associations, including during inner tuning. The separate single-cell embedding experiment supplies no features for this task.

| Forecast | Development MAE | Parent exclusion MAE | Mean absolute gap from the six RNA correlations |
|---|---:|---:|---:|
| Addition | 0.5236 | 0.5236 | 0.1069 |
| Own program | 0.4645 | 0.4636 | 0.0756 |
| All programs | 0.4467 | 0.4487 | **0.0448** |
| Strongest neighbor | 0.4694 | 0.4691 | 0.0674 |
| Random neighbor, exact mean | 0.4546 | 0.4539 | 0.0665 |
| Cell-resampling weights | 0.4586 | 0.4597 | 0.0498 |
| Equal weights | **0.4451** | **0.4477** | 0.0718 |

Lower values are better. Each program uses its frozen single-response RMS as the error unit. For the parent check we refitted the entire procedure 70 times, excluding all training doubles containing one parent. Its single response remained available. The two resulting losses for each pair were averaged first. The last column describes the original five pair folds.

![Measured and forecast correlations for all six relationships across 104 development pairs](../../stats/graph_guide/graph_guide_figuresNetworks.png)

Blue-green edges denote positive co-response and orange edges denote negative co-response. Every network shows the correlations among **outputs**. The connections used to choose **inputs** are shown separately below. None of these edges establishes regulation.

[Network SVG](../../stats/graph_guide/graph_guide_figuresNetworks.svg) · [All 42 correlations](../../stats/graph_guide/graph_guide_relationships.csv) · [Errors by fold and program](../../stats/graph_guide/graph_guide_errors.csv) · [Individual forecasts](../../stats/graph_guide/graph_guide_predictions.csv) · [Parent exclusions](../../stats/graph_guide/graph_guide_parentHoldouts.csv)

## A clear example for the presentation

For erythroid output the graph picked glycolytic enzymes in every fold. The choice survived **92.7% to 100%** of cell resamples within each training set. Yet using glycolysis as the extra predictor gave erythroid error of **0.3780**, compared with **0.3316** using G1/S instead. The G1/S alternative was identified by inspecting the development comparison. It would require a fresh evaluation before adoption.

The distinction is important. Two programs may respond together to the same perturbations, while the second program's measured parent shifts contribute little new information about what the first program's forecast will miss. This experiment tests that specific use of co-response for feature selection.

[Selection and vote heatmap](../../stats/graph_guide/graph_guide_figuresSelection.png) · [Editable SVG](../../stats/graph_guide/graph_guide_figuresSelection.svg) · [Inner and outer choices](../../stats/graph_guide/graph_guide_neighbors.csv) · [Penalty selection](../../stats/graph_guide/graph_guide_tuning.csv)

## How much did the choice matter?

Each of four outputs has three possible neighbors. The 81 maps assign one neighbor to each output and keep those assignments fixed across folds. All were scored. For the random reference, errors are averaged after scoring each prediction. In contrast, the equal-weight predictor averages three corrections before scoring. This distinction explains how the two controls can differ.

- **Strongest versus random.** The graph rule raised MAE by 0.0148, with a paired 95% range of +0.0039 to +0.0260. It won on 44 of 104 pairs. The fixed maps spanned 0.4380 to 0.4654. The graph can choose a different map in each fold, so its pooled error can fall outside that range. The maps share the same data and component predictions. Their ordering is descriptive.
- **Cell-resampling weights.** Each of 300 resamples of the training cells votes for the neighbor with the largest absolute association. Using the resulting vote shares lowered MAE by 0.0108 relative to the strongest neighbor. It raised MAE by 0.0134 relative to equal weights, with a paired range of +0.0029 to +0.0241. Its average correlation gap was smaller than equal weighting by 0.0220, with a range of −0.0382 to +0.0229 for the difference. That direction is uncertain.
- **All programs versus equal weights.** Equal weighting lowered MAE by 0.0015, with a range of −0.0150 to +0.0115. The all-program fit had the smallest observed correlation gap. Keep both as simple comparators. The evidence does not establish that either one will win on a new screen.
- **Post hoc tuning check.** Graph selection had higher MAE than random at each of the four shared fixed penalties. The excess ranged from 0.0011 to 0.0090. Tuning each candidate before applying the graph also gave the original 0.0148 gap. Penalty selection alone therefore seems unlikely to explain the pattern.

The ranges resample 104 pairs together across all programs and methods 10,000 times, keeping the fitted predictions fixed. Shared parent targets, reference pools and overlapping training folds limit the interpretation. These results describe one screen and four programs. They do not rule out other ways of learning a graph.

[All 81 maps](../../stats/graph_guide/graph_guide_randomMaps.csv) · [Paired error differences](../../stats/graph_guide/graph_guide_contrasts.csv) · [Relationship differences](../../stats/graph_guide/graph_guide_edgeContrasts.csv) · [Tuning sensitivity](../../stats/graph_guide/graph_guide_tuningSensitivity.csv)

## Single cells and the separate masking experiment

The previously identified DUSP9 + SNAI1 example shows why the size of the miss matters. G1/S shifted by −0.687 log₂ units. The graph predicted −0.120 and addition predicted +0.035. The heatmap displays 96 randomly sampled cells per group, ordered by library size, with the color scale capped at 80 UMIs per 10,000. The numeric shifts use all cells and lane-matched controls. The 480 pictured cells are a visualization sample from the 6,025-cell extract. We chose this example after observing a large error in the previous experiment.

[Single-cell heatmap](../../stats/graph_guide/graph_guide_figuresCells.png) · [Editable SVG](../../stats/graph_guide/graph_guide_figuresCells.svg) · [Cell extract](../../input/panel_k562s/panel_k562s_graphExampleCells.csv.gz) · [Extraction from the original count matrix](../../codes/score_links/score_links_graphExampleCells.py)

The second network display shows how hiding 21 marker genes changed the RNA relationships recovered by PCA and frozen scGPT across **105 single activations**. It uses the paired unmasked reference from the masking study. Those correlations have a different population and score definition from the double forecasts.

[Masking networks](../../stats/graph_guide/graph_guide_figuresMaskingNetworks.png) · [Editable SVG](../../stats/graph_guide/graph_guide_figuresMaskingNetworks.svg) · [Masking results](../embed_notes/embed_notes_maskingResults.md)

## Reproduce

The notebook bundles the frozen inputs and the 300 cell resamples. Run All refits all seven strategies, checks the 416 observed shifts, verifies the two historical feature comparisons, recomputes the correlations, redraws the figures and exports a ZIP. Open the extracted **figures/explore.html** locally to switch experiments and trace a relationship. From the project root the equivalent command is `PYTHONPATH=src python -m cdse_panel.graph_cli`.

The CPU notebook reproduced all 20 output files and the manifest byte for byte. The tests replace each validation fold's outcomes and resampled measurements and verify that the corresponding forecasts, learned neighbor weights and tuning results remain unchanged. The single-cell check separately rebuilds the four scores for each parent and the double.

[Tests](../../tests/model_tests/model_tests_graphGuided.py) · [Run receipt](../../stats/graph_guide/graph_guide_manifest.json) · [Project map](../README.md)
