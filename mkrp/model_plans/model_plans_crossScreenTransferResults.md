# Which RNA programs can we predict across screens?

**Cell cycle and DNA repair came closest to the accuracy of local training.** Using the original glycolysis + G1/S panel, the Wessels-trained model predicted these seven programs in Norman with 7.5% more error than a Norman-trained model. For the same group in the opposite direction, the gap was 53.4%. An assay that worked well inside Wessels, E2F + G2/M, lost its advantage when its prediction rule had to travel between screens.

## What the model could see

We trained on all 104 Norman K562 activation pairs and predicted all 136 Wessels THP-1 knockdown pairs, then reversed the experiment. The two sets of parental target genes were disjoint. For each destination pair we supplied the RNA responses to each parent alone and two scores calculated from 13 marker genes in cells carrying the double. We predicted the same 30 hidden program scores in separate cells carrying that double. Both assays had the same marker and cell budgets. This simulates a limited measurement of an existing double. Forecasting a double using only its parents is a separate comparison in the table below. [Prespecified protocol](model_plans_crossScreenTransferProtocol.md) · [Assays, target groups and cell splits](model_plans_panelRotationProtocol.md)

The ensemble started with the sum of the two parents. We fitted a ridge correction on the source screen and used its five pair folds and repeated cell halves to weight each program's correction. The primary analysis used the singles from each screen to express responses in comparable units. No hidden destination double was used to fit or rescale its forecast. We froze the protocol in `0ee0d0e` and the forecasts in both directions in `b2a61f8` before scoring them. Both development cohorts had informed earlier assay experiments, so this evaluates transfer between two known screens. Joung and the historical 27 Norman pairs were excluded. [Frozen forecasts, parameters and checksums](../../stats/trans_model/README.md)

As a leakage check, we removed the destination's hidden RNA arrays from the input archive and reran each direction. Both forecast files reproduced byte-for-byte. All 43,200 source-fold ridge predictions also matched the earlier within-screen forecasts. Stable gene identifiers confirmed the absence of shared perturbation targets after resolving four older names. [Verification tests](../../tests/model_tests/model_tests_screenTransferModels.py) · [Target identities](../../stats/trans_model/trans_model_targetIdentities.csv)

## Overall prediction error

The entries are mean absolute errors in units of the destination's single-perturbation response for each program. A smaller number is better. Each pair and each of the 30 hidden programs received equal weight. “Local” uses the same assay and ensemble fitted on the other four folds in the destination. It estimates the accuracy available if the team already had training doubles from that screen.

| Train → predict | Raw sum | Calibrated sum | Transferred parents only | Transferred glycolysis + G1/S | Transferred E2F + G2/M | Local glycolysis + G1/S | Local E2F + G2/M |
|---|---:|---:|---:|---:|---:|---:|---:|
| Norman → Wessels | 1.045 | 1.010 | 0.995 | **0.901** | 1.045 | 0.468 | 0.460 |
| Wessels → Norman | **0.769** | 1.013 | 1.052 | 0.993 | 1.037 | 0.664 | 0.665 |

Measuring glycolysis + G1/S reduced transferred parent-only error by **9.4% in Wessels and 5.6% in Norman**. It also beat raw addition by 13.7% in Wessels. In Norman, raw addition was more accurate than either transferred measured-panel model. The original panel had lower error than E2F by 0.144 in Wessels (paired 95% interval 0.126–0.162) and 0.044 in Norman (0.022–0.068). Removing every destination pair containing any one parent preserved both directions of that head-to-head result. Ridge alone gave the same panel ordering. [Group scores for ridge, ensemble and controls](../../stats/trans_score/trans_score_groupTransfer.csv) · [Paired intervals](../../stats/trans_score/trans_score_pairedContrasts.csv) · [Parent omission](../../stats/trans_score/trans_score_parentOmission.csv)

## Which groups traveled well?

![Gain from the two measured panels and excess error over locally trained models by hidden biological group](../../stats/trans_score/trans_score_figuresCrossScreenTransfer.png)

The left heatmap asks whether measuring 13 markers helps a model trained elsewhere. The original panel helped all six groups in both directions by point estimate. From Norman to Wessels, the biggest gains were for respiration and mitochondria (14.1%) and degradation (13.6%). For E2F + G2/M, only cell cycle and DNA repair improved in that direction.

The right heatmap asks how much accuracy local training adds. Cell cycle and DNA repair had the smallest relative gap in both directions with either assay. With the original panel, it was also the only group in Norman for which transfer beat raw addition (4.4% lower error). Degradation illustrates why the two comparisons matter. In Wessels, the original panel improved the transferred forecast for degradation, yet its error remained more than three times the locally trained error. The groups contain two to seven programs. Group rankings are descriptive and the smallest observed gap does not establish equivalence. [Editable heatmap](../../stats/trans_score/trans_score_figuresCrossScreenTransfer.svg) · [Pair-level errors](../../stats/trans_score/trans_score_pairLosses.csv.gz)

## Dependence on scaling and experimental context

If only source singles set the scale of the inputs and predictions, the original and E2F panels scored 1.139 and 1.273 respectively in Wessels. In Norman they scored 1.325 and 1.288, reversing the ordering there. Neither panel beat raw addition in either direction under this sensitivity analysis. All four errors were evaluated in precisely the same destination units as the primary results. Access to the destination's single-target measurements matters even when the two screens share the same program definitions.

The primary ensemble with the original panel predicted RNA shifts too low on average in Wessels (signed error −0.465) and too high in Norman (+0.567). The cell line, targeted genes, intervention technology and training sample size all change between directions. This design cannot assign the gap to any one of them. Training and evaluating within Wessels had previously favored E2F even across reciprocal guide arrangements. Taken together, the experiments show that an informative measurement can require a screen-specific relationship to predict other programs accurately. They do not establish which program biologically regulates another. [Reciprocal-guide check](model_plans_reciprocalPanelResults.md) · [Network comparison](model_plans_crossPanelGraphResults.md)

Intervals use 4,000 paired resamples of whole destination pairs with the fitted models held fixed. Pairs can share parents, so single-parent omission provides a separate sensitivity check. These intervals describe variation among the evaluated pairs and do not estimate variation across future laboratories or screens. [CPU Run All notebook](../../books/trans_score/trans_score_crossScreenTransfer.ipynb) · [What the project established and what remains](../../paper/README.md)
