# Does co-response ridge work for a target withheld from training?

**Yes.** On 104 Norman activation pairs, the biological panels had **4.76% lower error** than the mean of 499 size- and expression-matched random assignments. One random assignment predicted as well or better (one-sided P = 0.004). Each held target’s single-activation RNA was available only when making the prediction. Its profile supplied no information for selecting panels, fitting components or training ridge. [Frozen protocol](panel_plans_normanWholeTargetProtocol.md) · [Primary scores](../../stats/split_score/split_score_overall.csv)

![Biological ridge error compared with 499 matched random assignments and relative gains under the two split designs](../../stats/split_score/split_score_figuresNormanWholeTargetRidge.png)

The vertical line is the observed error. The shaded distribution contains the errors from all 499 random gene assignments. Each bar on the right compares the biological model with the average random model under that same evaluation. [Vector figure](../../stats/split_score/split_score_figuresNormanWholeTargetRidge.svg) · [All draw scores](../../stats/split_score/split_score_drawScores.csv) · [CPU Run All](../../books/genes_ranks/genes_ranks_normanWholeTarget.ipynb)

| Evaluation | Biological ridge MAE | Matched mean MAE | Error reduction | Random draws as good |
|---|---:|---:|---:|---:|
| Whole-target holdout, equal weight per pair | 0.5359 | 0.5626 | **4.76%** | 1 / 499 |
| Whole-target holdout, equal weight per target | 0.5578 | 0.5781 | 3.51% | 8 / 499 |
| Original five pair folds, same rebuilt panel recipe | 0.5223 | 0.5456 | 4.28% | 3 / 499 |

Under the primary split, adding the two parental responses scored **0.6227** and ridge using only the predicted program’s parental responses scored **0.5551**. Adding the biological co-response panels to that ridge reduced its error by **3.47%**. The model therefore also improved on using no auxiliary panels. All scores are mean absolute errors in units of each program’s single-perturbation response scale. [Baselines and weighting](../../stats/split_score/split_score_overall.csv) · [Pair-fold reference](../../stats/split_score/split_score_bridge.csv)

## What was withheld?

For each of the **70 targets**, we set aside all doubles containing it. We discovered panels from the other 104 single activations, learned three principal components using only training-pair parents, and fitted ridge on the remaining 94–103 doubles. For a held pair such as A + B, one prediction comes from the model trained without A and another from the model trained without B. Both predictions use A’s and B’s measured single responses. We averaged their errors so that each pair counts once across the 32 programs. [Split sizes](../../stats/genes_split/genes_split_trainingScopes.csv) · [Fold-specific markers](../../stats/genes_split/genes_split_memberships.csv.gz)

The supplied register preserves the earlier co-response panels and a description of clustering genes that respond together across singles. The precise discovery settings were unavailable. We froze a reconstruction that selects 500 variable eligible genes and groups them by their response profiles. Every held-target run produced seven panels of ten markers. The 499 random assignments used the same gene maps as before and matched each fold’s panel sizes, overlap and approximate basal expression. The earlier **5.01%** result used the supplied memberships. With the reconstructed recipe on the original pair folds, the corresponding gain was **4.28%** (P = 0.008). Fold composition, training size and response scaling also change under whole-target holdout. [Panel reconstruction](panel_plans_normanWholeTargetProtocol.md) · [Original matched-family result](panel_plans_matchedRandomFeatureResults.md)

## How broadly did it help?

**57 of 70 targets** and **31 of 32 programs** had lower error than their matched random mean. Equal target weighting yielded a **3.51%** gain (P = 0.018). A separate sensitivity check removed all scored pairs containing each target in turn. The overall gain ranged from **4.20%** without CEBPE pairs to **5.37%** without TBX3 pairs. Targets contribute between one and ten pairs each. The individual target and program comparisons are descriptive. [Target scores and counts](../../stats/split_score/split_score_targetScores.csv) · [Program scores](../../stats/split_score/split_score_programScores.csv) · [Scoring omissions](../../stats/split_score/split_score_targetDeletions.csv)

The data support using RNA programs learned from other perturbations to help forecast a new target’s combinations **when its single response is measured**. The random controls match basal expression and detection. Selecting genes that respond strongly across singles and grouping genes that respond together can both contribute to the gain. The experiment evaluates their combined benefit within Norman. A [follow-up shuffle of these same genes](panel_plans_normanGroupingResults.md) isolates the predictive value of their panel assignments.

The donor maps matched the original archive. Replacing a held single’s RNA left its fold’s memberships and other singles’ features unchanged. Independent PCA and ridge calculations reproduced 3,072 checked errors to within 10⁻¹³. Analysis used only Norman development doubles. Joung remained sealed. [Fit record](../../stats/genes_split/genes_split_fitManifest.json)
