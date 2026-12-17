# Which measured panel best predicts each hidden program group?

Use the same 104 Norman activation pairs and 136 Wessels knockdown pairs, five folds and opposite-cell measurements (seeds 4480 and 4500). Each assay uses identical double cells, control cells, count normalization, 30 hidden marker sets, RNA outcomes and single-response scales. Train each screen separately. Keep both orientations of a pair together. Exclude Joung and the historical Norman 27.

## Seven fixed assays

Each assay measures 13 distinct genes and supplies two equally weighted RNA scores, one with nine genes and one with four.

| Assay | Nine-gene score | Four-gene score |
|---|---|---|
| Original | Glycolytic enzymes | G1/S replication |
| Cell cycle | E2F targets | G2/M checkpoint |
| Bioenergetics | Oxidative phosphorylation | Fatty acid metabolism |
| Growth | MYC targets V1 | mTORC1 signaling |
| Proteostasis | Unfolded protein response | Protein secretion |
| Redox and hypoxia | Reactive oxygen species pathway | Hypoxia |
| Inflammatory response | Interferon alpha response | TNF-alpha signaling via NF-kB |

Freeze the original 13 markers. For each alternative in the order above, intersect the source Hallmark memberships across screens, exclude perturbed targets and all 749 original marker IDs, and require at least 5% control detection and 1 control CPM in both screens. Select each score's markers by descending minimum detection fraction across screens, then minimum CPM, then stable gene ID in ascending order. Reserve each marker for its first assay. The 91-marker register was frozen before measuring doubles, SHA256 3817127055e8db6565d444c7299d7ff804a509c5767a7e3cf13ee1af564cf426. The short readouts are proxies for the named signatures. Matching marker and cell counts still allows differences in transcript expression and precision. [Frozen markers and control evidence](../../stats/assay_input/assay_input_assayMarkers.csv) · [Hallmark source](https://pubmed.ncbi.nlm.nih.gov/26771021/) · [Prior assay](model_plans_crossPanelProtocol.md)

## Fitting and panel choice

Use the published residual ridge and repeatability-penalized ensemble. Give all primary fits the same nine parent-single features (three symmetric features for the hidden outcome and each of the two original central scores). Add just two measured-double features for each assay. Hold each central measurement fixed when calculating the ensemble’s parent-repeatability penalty. Include a common parent-only control. Verify original measured and unmeasured predictions against the prior outputs. As a sensitivity, give both versions the two candidate scores’ parental features as well, omitting duplicates for the original assay.

For each group and model, test a separate policy that chooses a measured assay using only the outer fold’s training pairs. Choose the lowest inner standardized MAE averaged across both orientations, breaking ties by assay ID. For ensemble selection, fit mixing weights without the inner evaluation fold. Compare held-out choices against no assay and against always measuring the original panel. Test the choice for all 30 outcomes separately. Choosing a single assay for a specified group respects the 13-marker budget. Implementing different group choices simultaneously may require additional measurements.

As a secondary ridge comparison, test whether all hidden programs can share one response direction for the two measured scores. Rank one constrains their slopes to be proportional across programs. Rank two is the unrestricted fit. Select rank on inner folds across all 30 outputs. Keep the nine parent-feature slopes independent across outcomes.

## Evaluation and figures

Compute absolute RNA errors divided by each hidden program's frozen single-response scale. Average both orientations and the endpoints within a group before comparing errors across pairs. Report standardized MAE, absolute and percent reduction from the common parent-only baseline, and intervals from 4,000 paired whole-pair bootstrap draws. The six groups comprise 7 cell cycle and DNA repair, 5 respiration and mitochondria, 6 metabolism, 7 RNA and translation, 3 stress and 2 degradation programs. For the overall comparison weight all 30 endpoints equally.

The primary heatmap shows ensemble percentage gains on one scale across screens. Rank the seven assays by held-out MAE and report each leading panel, its runner-up, their difference and how often training alone selected the leader. Compute simultaneous 95% intervals for all 21 pairwise assay contrasts within each screen, group and model using the paired bootstrap maximum standardized deviation. Call a leader distinguishable only when it beats all six alternatives by this criterion. These intervals condition on the development predictions and do not adjust across groups or screens. Report ridge and the candidate-parent sensitivity as well. Network links denote group prediction. [Previous graph experiment](model_plans_crossPanelGraphResults.md)
