# Do the genes in a panel matter for prediction?

**Norman co-response gave the clearest evidence.** The seven panels group genes whose RNA changes together across single-gene activations. With ridge, those genes predicted the double activations more accurately than all 499 matched random assignments. The primary penalized ensemble also benefited, though none of its ten family-by-screen comparisons passed the prespecified 5% threshold after Holm adjustment.

![Percent error reduction for biological panels against their matched random distributions in both screens and both models](../../stats/match_score/match_score_figuresMatchedRandomFamilies.png)

The diamond shows the biological genes. Zero is the mean random-panel error for that family and model. Values to the right indicate lower error. The shaded shape spans the middle 95% of the 499 refits. The star marks the secondary ridge result that passed adjustment across its ten comparisons. [Vector figure](../../stats/match_score/match_score_figuresMatchedRandomFamilies.svg) · [Scores and intervals](../../stats/match_score/match_score_familyComparison.csv) · [CPU Run All](../../books/genes_ranks/genes_ranks_matchedRandomFamilies.ipynb)

## Error reduction against the matched random mean

| Auxiliary family | Norman ensemble | Norman ridge | Wessels ensemble | Wessels ridge |
|---|---:|---:|---:|---:|
| Manual | +1.50% | +2.09% | +1.09% | +0.80% |
| Hallmark | −0.63% | −0.70% | +0.58% | +0.48% |
| CollecTRI | −1.52% | −1.32% | +1.91% | +1.86% |
| Control NMF | −1.34% | −2.01% | +2.75% | +2.76% |
| Co-response | +3.97% | **+5.01%** | +0.63% | +0.62% |

- **Norman co-response.** Ensemble error was 0.5153 versus 0.5366 for the average matched draw. Four random draws did as well or better (one-sided P = 0.010, adjusted P = 0.100). Ridge error was 0.5158 versus 0.5430. None of the draws matched it (P = 0.002, adjusted P = 0.020). The larger ridge advantage reflects its weaker random baseline as well as its performance with biological genes. The biological ensemble and ridge had nearly identical absolute error.
- **Wessels control NMF.** The ten panels learned from control cells gave the largest mean improvement in knockdown. Ensemble error was 0.3719 versus 0.3824, and 38 random draws performed as well or better (P = 0.078, adjusted P = 0.702). All five biological families had lower average Wessels error than their respective random controls. The variation between random assignments leaves the individual family advantages uncertain.
- **Why the control matters.** Adding extra genes alone can improve prediction. In Norman, the CollecTRI ensemble reduced scaled error by 0.0095 relative to using only the two parental scores for the outcome program. Its randomized equivalents reduced error by 0.0175 on average. The earlier improvement over the core model therefore cannot, on its own, establish that transcription-factor pathway membership explains the gain. [Earlier family comparison](panel_plans_familyForecastResults.md)

The [Norman program breakdown](panel_plans_normanCoresponseAttribution.md) traces the ridge gain to its 32 RNA scores and checks sensitivity to removing every pair containing each target in turn.

## What stayed fixed?

Each screen used the original five folds, identical double outcomes and the existing 32 RNA program scores. The folds held out 104 Norman development pairs and 136 Wessels pairs in rotation. Every matched draw preserved the number and size of panels, marker reuse, within- and between-family overlap, feature count and access to the same parent singles. Genes were exchanged within 128 groups of similar control abundance and detection. All 749 outcome-marker genes were excluded from auxiliary features. The model relearned its three principal components and ridge coefficients inside training partitions. The ensemble learned its correction weights from inner-fold predictions and ten repeated splits into disjoint parent-cell halves. Joung and the historical Norman 27 were kept outside this analysis. [Design frozen before random forecasts](panel_plans_matchedRandomFeatureProtocol.md) · [Refit receipt](../../stats/match_model/match_model_fitReceipt.json)

## How much uncertainty is there?

Across 4,000 paired resamples of the held-out combinations, the Norman co-response ensemble advantage averaged 0.0213 scaled error units (95% interval 0.0091–0.0337). For Wessels NMF it was 0.0105 (0.0013–0.0204). These intervals measure pair sampling with the *average* matched baseline held fixed. The randomization test also asks how often an individual gene assignment performs as well as the biological one. The latter was the registered criterion for the claim about gene membership. Combinations can share a target. [Per-pair errors](../../stats/match_model/match_model_pairErrors.csv.gz) · [Draw averages](../../stats/match_model/match_model_drawErrors.csv)

The control matches basal expression approximately. The largest average within-family 95th-percentile differences in panel-mean log2(1 + CPM) were 0.56 for Norman manual and 0.56 for Wessels NMF. The corresponding values for Norman co-response were 0.054 log2 units and 0.94 percentage points in detection. Matching deliberately leaves differences in responsiveness and co-expression available to the biological panels. The Norman result supports using co-responding genes to forecast new combinations of measured singles. Individual gene mechanisms, prediction for entirely new targets, and transfer of those gene groups to another screen require separate evidence. [Norman match diagnostics](../../stats/match_model/match_model_normanMatching.csv.gz) · [Wessels match diagnostics](../../stats/match_model/match_model_wesselsMatching.csv.gz)
