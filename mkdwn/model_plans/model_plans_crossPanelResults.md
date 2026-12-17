# Can a small measured panel help predict other programs?

Yes, on held-out gene combinations in both screens. Measuring 13 genes in one group of double-perturbation cells reduced the ensemble’s error on 30 programs scored in a different group by **3.95% in Norman** and **5.90% in Wessels**. In Wessels the benefit fell to **1.20%** when the input and outcome came from opposite guide arrangements. That stricter comparison was compatible with zero gain.

## What did the model know?

For each double, both versions knew the RNA response to the two parent singles. The second version also received two scores from the actual double, glycolytic enzymes (9 genes) and G1/S replication (4 genes). Its task was to predict the mean RNA shifts of the other 30 programs in different cells exposed to the same perturbation. We removed the 13 input marker IDs from all hidden scores, including those calculated in the parents. This removed PCNA from the S-phase and replication-fork readouts and MCM2 and MCM7 from origin licensing. Each retained readout had at least four markers. These measurements simulate the information available from a small panel within a whole-transcriptome assay. Normalization still uses the full endogenous RNA library size. [Marker definitions](../../stats/panel_input/panel_input_markerDesign.csv) · [Frozen protocol](model_plans_crossPanelProtocol.md)

Norman contributed 104 K562 activation pairs and Wessels contributed 136 THP-1 knockdown pairs. We fitted each screen separately on its original five folds, withholding entire combinations. For every held-out pair we measured the central panel in half A and evaluated predictions on half B, then refitted with A and B reversed. Each half had separate double cells and separate control cells. We fitted the existing residual ridge and the ensemble that shrinks its correction toward addition according to parent-single repeatability. The only difference within a model comparison was access to the measured central scores. The 27 historical Norman pairs and Joung outcomes were excluded. [Norman partitions](../../stats/panel_input/panel_input_normanPartitions.csv) · [Wessels partitions](../../stats/panel_input/panel_input_wesselsPartitions.csv)

## Prediction accuracy

| Screen | Model | Parent singles only | Singles + measured panel | Error reduction | 95% interval for absolute reduction |
|---|---|---:|---:|---:|---:|
| Norman | Ridge | 0.7043 | 0.6724 | 4.53% | 0.0119 to 0.0531 |
| Norman | Penalized ensemble | 0.6909 | 0.6636 | 3.95% | 0.0116 to 0.0440 |
| Wessels | Ridge | 0.4968 | 0.4670 | 6.01% | 0.0169 to 0.0419 |
| Wessels | Penalized ensemble | 0.4971 | 0.4677 | 5.90% | 0.0165 to 0.0416 |

![Ridge and ensemble error reduction by screen and hidden program group](../../stats/panel_score/panel_score_figuresMeasuredPanelGain.png)

*Bars extending right of zero indicate that measuring the central panel lowered held-out error. Whiskers are 95% intervals from 4,000 paired resamples of whole gene combinations. Errors are mean absolute differences between predicted and observed program shifts, divided by the program’s root-mean-square single response (floor 0.05). Overall scores give all 30 programs equal weight and average both orientations within a pair.* [Vector figure](../../stats/panel_score/panel_score_figuresMeasuredPanelGain.svg) · [Scores and intervals](../../stats/panel_score/panel_score_overall.csv) · [Program, group and fold breakdown](../../stats/panel_score/panel_score_primaryBreakdown.csv)

The ensemble improved the average error for 27 of 30 programs in Norman and 29 of 30 in Wessels. In Norman, RNA and translation gained the most among the six groups (0.0415 standardized MAE), while stress response worsened slightly (0.0060). In Wessels, metabolism (0.0429) and cell cycle and DNA repair (0.0412) had the largest average gains. At the level of individual combinations, 69 of 104 improved in Norman and 91 of 136 in Wessels.

## How sensitive was the gain?

| Ensemble check | Norman | Wessels |
|---|---:|---:|
| Primary gain with both measured scores | 0.0273 | 0.0294 |
| Gain averaged across 10 cell partitions | 0.0290 | 0.0233 |
| Gain using half as many central cells, same hidden cells | 0.0239 | 0.0134 |
| Gain when both models also have the leading parent-family features | 0.0163 | 0.0180 |

These entries are absolute reductions in standardized error. Each of the ten partitions gave a positive gain in each screen. Giving both models additional co-response features in Norman or control-NMF features in Wessels reduced the benefit of assaying the double. Supplying an unrelated double’s two measured scores instead of the correct pair’s scores raised the primary ensemble error to 0.6930 in Norman and 0.5008 in Wessels. [Sensitivity contrasts](../../stats/panel_score/panel_score_sensitivityContrasts.csv) · [Parent-omission sensitivity](../../stats/panel_score/panel_score_parentSensitivity.csv)

**Guide-order check.** In 86 Wessels pairs, both physical orders of the two targeting guides had enough cells to evaluate independently. On these exact pairs the ensemble gained 0.0282 (95% interval 0.0130 to 0.0433) when both cell halves mixed guide orders. Reading the central panel from one order and the hidden RNA from the reciprocal order yielded a gain of 0.0062 (−0.0036 to 0.0160). The decline in gain was 0.0220 (0.0083 to 0.0347). This limits the evidence that the information transfers across guide arrangements. Guide order, measurement depth and changes in the cell populations can all contribute to the difference.

## Which programs supplied information?

![Selected conditional predictive links from glycolysis and G1/S to hidden programs](../../stats/panel_score/panel_score_figuresConditionalPredictiveLinks.png)

In Norman, measuring glycolysis added the most information about purine synthesis and mitochondrial ribosome RNA. Measuring G1/S improved forecasts for DNA repair and the replication fork, even after shared markers were removed. In Wessels, G1/S instead helped most with pyrimidine/dNTP synthesis and serine/glycine/one-carbon metabolism. These examples identify programs whose responses can be read out indirectly. Shared variation in growth state could produce these patterns without one program regulating the other.

*Line thickness is the decrease in held-out ridge error when the listed central score is added with the other central score already present. Among links with positive gains and a consistent coefficient sign in at least nine of ten fold/orientation fits, the figure shows the strongest two per central score and screen. All eight displayed slopes were positive in ten of ten fits. Gray nodes mark endpoints selected only in the other screen. Selection used development data, and the folds overlap in training pairs.* [Vector network](../../stats/panel_score/panel_score_figuresConditionalPredictiveLinks.svg) · [All 120 estimated contributions](../../stats/panel_score/panel_score_conditionalLinks.csv) · [Display rule frozen before fitting](model_plans_crossPanelLinksDesign.md)

## What does this establish?

A partial RNA measurement of a combination carries information about RNA in other cells with the same treatment. The result supports a conditional prediction task, which requires assaying the double. A prospective 13-gene assay, transfer between cell lines, and causal regulation would each require separate validation.

Improved average predictions did not consistently recover the relationships among all 30 hidden programs. Across 435 program pairs, adding the central panel changed the ensemble’s mean absolute correlation error for RNA shifts from 0.102 to 0.106 in Norman and from 0.118 to 0.103 in Wessels. For departures from addition, it changed from 0.145 to 0.158 and from 0.154 to 0.113, respectively. The measured ensemble also recovered 40 of 685 signed large-departure calls in Norman and 276 of 863 in Wessels, compared with 20 and 264 from singles alone. Those totals count scoring opportunities across both cell orientations, so the same biological event may appear twice. [Relationship errors by orientation](../../stats/panel_score/panel_score_primaryCorrelations.csv) · [Directional precision and recall](../../stats/panel_score/panel_score_primaryEvents.csv)

## Reproduce

Run the CPU notebook from the repository checkout. It refits both screens from the frozen measurements, reproduces the score tables and figures in a temporary directory, and checks the results against the archived outputs. Independent replay of the primary forecasts agreed within 5 × 10⁻¹² RNA units. The subsequent graph comparison tested how much hidden-program links added on exactly these folds and inputs. [Learned and rewired graphs](model_plans_crossPanelGraphResults.md) [Run All notebook](../../books/panel_graph/panel_graph_crossPanelForecasts.ipynb) · [Independent replay](../../stats/panel_score/panel_score_modelReplay.json) · [Next model comparison](model_plans_crossPanelPrediction.md)
