# Which Norman relationships have support in the literature?

**One genetic interaction has a close published comparison.** The combined activation of CBL and CNN1 raised erythroid markers in the original study and in our scoring of the same screen. **Two of six program correlations have directionally similar K562 experiments.** None of the six had an independent replication of the same RNA scores across comparable double activations in the studies reviewed.

## A published interaction we can identify on the figure

[Norman et al., Science, Fig. 3](https://arcinstitute.org/work/science.aax4438.pdf) reported a synergistic CBL–CNN1 genetic interaction in their fitness screen, followed by erythroid marker induction in K562 and supporting work in HUDEP2 cells. Two reported K562 markers are in our four-gene erythroid panel. This makes the pair a useful check on our processing of the source data.

| K562 double versus control | Norman et al. | Our 279-cell double |
|---|---:|---:|
| SLC25A37 | 13-fold | 13.30-fold |
| GYPA | 2-fold | 2.13-fold |

Our ratios equal two raised to each [lane-matched marker shift](../../stats/train_addit/train_addit_developmentMarkerEffects.csv), with the [0.05 CPM offset](panel_notes_responseScoring.md). All four markers rose. The [erythroid program](../../stats/train_addit/train_addit_developmentAddition.csv) shifted +0.861 log₂ units with CBL, +1.306 with CNN1 and +2.537 with both. The double exceeded their sum by +0.370 before rounding. This contrast uses our own score and additive reference. It is distinct from the paper’s fitness interaction statistic. The HUDEP2 experiment did not estimate our four-marker contrast.

Show the combined intervention and its measured erythroid response in a separate inset labeled **Published genetic interaction · same K562 screen**. The close marker agreement is a positive check on scoring. It cannot establish independent prediction accuracy.

## Evidence for the six program correlations

Each ρ is a Spearman correlation between [measured RNA shifts](../../stats/graph_guide/graph_guide_relationships.csv) across the **104 development doubles**. The range shows how each estimate changes when we omit every double involving one parent, repeating for all 70 parents. These are sensitivity ranges, not confidence intervals.

| Program pair | ρ | Parent omission range | Evidence from primary studies |
|---|---:|---:|---|
| G1/S and glycolytic enzymes | +0.354 | +0.315 to +0.428 | **Similar direction in K562.** [Gao et al.](https://pubmed.ncbi.nlm.nih.gov/32546972/) reported reduced proliferation and glycolytic activity after a drug exposure. Proliferation and glycolytic activity are broader functional readouts than our selected transcripts. |
| Glycolytic enzymes and erythroid output | −0.334 | −0.414 to −0.252 | **Similar direction in K562.** [Mochizuki et al.](https://pubmed.ncbi.nlm.nih.gov/41173783/) measured lower glycolytic flux after erythroid differentiation. Transcript abundance alone cannot establish flux. |
| G1/S and erythroid output | −0.024 | −0.063 to +0.068 | **Separable responses.** [Baliga et al.](https://pubmed.ncbi.nlm.nih.gov/9116119/) found that hemin-induced K562 differentiation could occur without arresting DNA synthesis. Our association changes sign when certain parents are removed. |
| G1/S and MHC-I loading | −0.146 | −0.197 to −0.078 | **Separable responses.** [Chen et al.](https://pubmed.ncbi.nlm.nih.gov/2431285/) found that interferon increased class I and B2M expression in K562 while several proliferation-related transcripts remained unchanged. The paper did not score our replication panel. |
| MHC-I loading and erythroid output | −0.202 | −0.250 to −0.092 | **Separable responses.** In [the same K562 study](https://pubmed.ncbi.nlm.nih.gov/2431285/), γ-globin was stable during class I induction. That erythroid marker is outside our four-gene score. |
| MHC-I loading and glycolytic enzymes | −0.245 | −0.327 to −0.185 | **Different biological context.** [Cai et al.](https://pubmed.ncbi.nlm.nih.gov/41468795/) linked lactate to reduced antigen presentation in small-cell lung cancer subtype A. We found no matching K562 result in this review. Our assay measures neither lactate nor surface presentation. |

Highlight only the first two lines as **Similar direction in K562 studies**. Keep all six edges undirected. Use one visual cue for the literature annotation and reserve color and thickness for the measured sign and magnitude. The literature review followed inspection of the data and supplied no model inputs. It is a targeted check, with no claim of exhaustive coverage.

## Reading the sensitivity check

We pivoted [the observed shifts](../../stats/train_addit/train_addit_developmentAddition.csv) into one row per unique target pair and one column per program. For each parent we removed any row where it appeared in either position and recomputed all six rank correlations. Five signs survived every omission. The nearly zero G1/S–erythroid estimate ranged from −0.0625 after removing TGFBR2 pairs to +0.0681 after removing CEBPE pairs. No single parent accounted for either highlighted sign. Repeated parent targets, shared reference cells and changes in cell-state composition can still contribute to the associations.

The [105-target analysis](../embed_notes/embed_notes_edgeStability.md) uses UCell shifts across singles. It answers a separate question and shares the source screen. The [graph-guided prediction experiment](../score_notes/score_notes_graphResults.md) tests whether a strong association helps choose predictors. Literature support for related biology does not guarantee a gain in forecast accuracy.

[Program definitions](panel_notes_biologicalReview.md) · [Edge interpretation](panel_notes_biologicalScope.md) · [Project map](../README.md)
