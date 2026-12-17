# How many local doubles does each RNA program group need?

**Two groups reached supported 90% recovery with the fewest local doubles in both directions. They were respiration and mitochondria (five programs) and degradation (two programs).** With glycolysis + G1/S as the measured panel, both groups needed 32 Wessels knockdown pairs or 40 Norman activation pairs on the tested grid. The overall supported budgets of 48 and 56 masked larger requirements for some groups.

![Heatmap of mean and uncertainty-supported local training budgets by biological group and transfer direction](../../stats/group_adapt/group_adapt_figuresGroupRecovery.png)

| Hidden group | Programs | Norman → Wessels, average | Norman → Wessels, 95% support | Wessels → Norman, average | Wessels → Norman, 95% support |
|---|---:|---:|---:|---:|---:|
| Cell cycle and DNA repair | 7 | 48 | 108–109 | 83–84 | Unreached |
| Respiration and mitochondria | 5 | 32 | 32 | 32 | 40 |
| Metabolism | 6 | 48 | 56 | 64 | 83–84 |
| RNA and translation | 7 | 48 | 56 | 40 | 48 |
| Stress response | 3 | 48 | 56 | 56 | 83–84 |
| Degradation | 2 | 32 | 32 | 32 | 40 |

Counts are labeled pairs available for training per fold. A range means the first tested crossing occurred at the full training budget, which differed by one pair across folds. The preceding tested budget was 64. No budgets between 64 and full were evaluated. Across five folds, each of the 136 Wessels pairs or 104 Norman pairs received a held-out prediction. At each group’s first average crossing, local-only training on the same number of pairs had slightly lower or essentially equal mean error to adaptation. Both fitted rules beat raw addition at those budgets. [Editable heatmap](../../stats/group_adapt/group_adapt_figuresGroupRecovery.svg) · [Run All notebook](../../books/trans_score/trans_score_groupAdaptation.ipynb)

## Why cell cycle and DNA repair looks different

The [seven-program follow-up](model_plans_normanCycleRecoveryResults.md) compares all three prediction methods in Norman and separates each program’s contribution to the mean from its contribution to sampling variance.

When predicting Norman cell cycle and DNA repair, the source model already had an error of 0.8392, compared with 0.7752 for full local training. Closing 90% of that small gap required getting within 0.0064 of the local model. With all 83–84 local pairs, the adapted model scored 0.7772 against a target of 0.7816. Its average cleared the target, but the joint lower confidence bound for the recovery margin was −0.0080. The available pairs establish an average improvement while leaving uncertainty about whether it reliably reached 90%. For comparison, the respiration group in the same direction began at 1.1513, leaving a much larger gap to its full-local error of 0.5039. The earlier recovery of respiration reflects its progress relative to that larger initial gap.

In Wessels cell cycle and DNA repair, the average crossed at 48. The joint lower bound was still just below zero at 64 (−0.0012) and cleared zero when all 108–109 training pairs were used. The heatmap accounts for checking all six groups together. Checking this Wessels group alone across budgets would have placed its supported crossing at 64. The registration and tables specify both calculations. [Group curves and uncertainty](../../stats/group_adapt/group_adapt_groupCurves.csv)

## How to read the budgets

A local double is one destination-screen gene pair with reference RNA measured for its hidden programs. We used the same five held-out pair folds and 40 nested training draws as the overall learning curve. The model received the parent singles and two measured panel scores from one half of the double's cells. Its accuracy was scored against hidden RNA in the other half. The primary measured panel was glycolysis + G1/S. E2F + G2/M used the same 13-marker budget and hidden endpoints in a separate comparison. [Design frozen before group scoring](model_plans_groupAdaptationProtocol.md) · [Overall learning curve](model_plans_localAdaptationResults.md)

Each of the 30 hidden RNA programs belonged to one group. Within a group we gave each program equal weight and calculated an error for each held-out pair. For example, the cell cycle and DNA repair result averages seven hidden programs, while degradation averages two. We compared the adapted model with local-only training and raw addition on the same pairs. A model's error is the mean absolute RNA prediction error in units set by the destination's single perturbations. Smaller is better. [Frozen program groups](../../codes/panel_score/panel_score_endpointGroups.py)

The recovery target is specific to the group and direction. It lies 90% of the way from the frozen source model's error to the error of local-only ridge trained on the other four destination folds. An **average crossing** is the first tested budget that meets that target and continues to meet it at every larger budget. A **supported crossing** also clears the simultaneous one-sided 95% uncertainty bound, calculated jointly across the six groups and twelve budgets within that direction and assay. The bootstrap resamples whole evaluation pairs within their folds after averaging over training draws. It measures uncertainty on these two screens. Each gene pair can share a component gene with another pair. [Group thresholds and reference errors](../../stats/group_adapt/group_adapt_groupRecovery.csv) · [Errors by group, model and budget](../../stats/group_adapt/group_adapt_groupCurves.csv)

## Sensitivity to which panel is measured

With E2F + G2/M as the measured panel, supported budgets in Wessels were 56 for cell cycle and DNA repair, 32 for respiration and mitochondria, 40 for metabolism, 40 for RNA and translation, 48 for stress, and 32 for degradation. Switching assays preserved all six supported budgets in Norman, including the unresolved cell-cycle threshold. Each assay has its own source and full-local error, so a smaller recovery budget alone does not establish which assay reaches a common absolute error first. [Scores for both assays and all comparators](../../stats/group_adapt/group_adapt_groupCurves.csv)

The count-weighted group errors reproduced the 230,400 earlier pooled records within 5.1 × 10⁻¹² across all stored model errors. Joung and the historical Norman 27 stayed sealed. [Hidden program roster](../../stats/group_adapt/group_adapt_groupRoster.csv) · [Reproduction checks](../../stats/group_adapt/group_adapt_fitReceipt.json)
