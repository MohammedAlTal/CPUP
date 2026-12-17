# Which panel families help predict the same RNA outcomes?

Seven co-response panels gave the lowest mean ensemble error on Norman development pairs. The ten control-NMF panels led on Wessels. In each screen, the leading family improved on the same ensemble using only the two singles for the program being predicted. The margin over the second-ranked family was uncertain. [Ranked table with counts and gains](../../stats/class_score/class_score_developmentRankedFamilies.csv) · [All models and paired intervals](../../stats/class_score/class_score_developmentMetrics.csv)

![Held-out error reductions for ridge and the repeatability-penalized ensemble across five families in Norman and Wessels](../../stats/class_score/class_score_figuresCommonFamilyDevelopment.png)

The left column shows the reduction in standardized mean absolute error relative to adding the two singles. The dashed line shows how much can be gained from calibrating their sum alone. The right column compares each augmented model to its own three-feature version using only the anchor program. A positive value favors the extra family measurements. Bars give 95% percentile intervals from 4,000 paired resamples of gene pairs. Each panel has its own horizontal scale. [Vector plot](../../stats/class_score/class_score_figuresCommonFamilyDevelopment.svg)

The [matched random-feature control](panel_plans_matchedRandomFeatureResults.md) asks how much of each improvement depends on the identities of the panel genes.

## Common outcomes

Each family predicted the same 32 frozen RNA scores for the same held-out doubles. The core ridge uses the sum, absolute difference and product of the two single-knockdown or single-activation responses. The augmented ridge adds these three features for each of three family-derived principal components. The ensemble learns how much ridge correction to add, with a penalty on forecasts that change when single cells are divided in half. Inner folds learn the ensemble weights. Outer folds measure error. The 749 genes defining the 32 outcomes were removed from all auxiliary family inputs. Each model retained the same anchor singles to provide its additive baseline. The marker mask applies when scoring the auxiliary inputs. Panel discovery can still reflect how genes co-vary with the anchor genes in permitted controls or singles. [Frozen protocol](panel_plans_familyModelProtocol.md) · [CPU Run All](../../books/panel_specs/panel_specs_fivePanelFamilies.ipynb)

| Family | Norman rank | Ridge MAE | Ensemble MAE | Wessels rank | Ridge MAE | Ensemble MAE |
|---|---:|---:|---:|---:|---:|---:|
| Co-response | 1 | 0.5158 | 0.5153 | 3 | 0.3826 | 0.3829 |
| Manual | 2 | 0.5301 | 0.5276 | 2 | 0.3822 | 0.3824 |
| Hallmark | 3 | 0.5344 | 0.5297 | 5 | 0.3878 | 0.3879 |
| CollecTRI | 4 | 0.5327 | 0.5306 | 4 | 0.3835 | 0.3837 |
| Control NMF | 5 | 0.5479 | 0.5403 | 1 | 0.3716 | 0.3719 |

For Norman, raw addition scored **0.6222**, calibrated sum **0.5403**, and the core penalized ensemble **0.5401**. Co-response reduced core ensemble error by **0.0248** (paired 95% interval **0.0080 to 0.0413**), with improvements for 27 of the 32 outcomes. For Wessels, the corresponding baselines were **0.9701**, **0.4032** and **0.3985**. Control NMF reduced core ensemble error by **0.0265** (**0.0143 to 0.0390**), with improvements for 28 of 32 outcomes. Wessels is a separate five-fold refit on 136 knockdown pairs. This tests whether the procedure works in a second screen. [Per-program errors](../../stats/class_score/class_score_developmentPanelErrors.csv)

The respective development leaders stayed first in all 70 Norman and 24 Wessels checks that removed from the score every pair containing one parent. However, the paired intervals for the lead over manual panels included zero in both screens. Parent omissions assess sensitivity of the measured ranking, and pairs sharing a parent are correlated. Neither check supplies an independent biological replicate. [Rank sensitivity](../../stats/class_score/class_score_developmentLeadSensitivity.csv)

## What explains the different rankings?

- **Norman co-response.** Across the seven disjoint-marker input panels, the median split-half rank agreement of the single-target scores was 0.938. Co-response features measured in the parents improved forecasts for DNA replication, purine synthesis and spliceosome RNA. These clusters were built from single perturbations, and the task holds out new combinations of known singles. Whole-target generalization is a separate question.
- **Wessels control NMF.** Three principal components captured 80% of training-parent variation for NMF, compared with 45% for CollecTRI. The NMF measurements improved purine-synthesis MAE from 0.415 to 0.299, but worsened glycolytic-enzyme MAE from 0.673 to 0.690. Its predictive signal can survive imperfect marker stability. With only 142 Wessels S controls, the median pair of matched half-sample NMF factors shared just **0.5 of 25** top genes, versus **7.5** across 2,425 Norman controls. Treat the Wessels coordinates as predictive RNA summaries until particular factors receive independent biological validation.
- **Coverage and compression.** Removing the outcome genes left 15 of 45 eligible manual inputs in Norman and 11 of 41 in Wessels. CollecTRI retained hundreds of inputs, but the same three-component budget captured less of their variation. Norman NMF inputs were themselves repeatable (median 0.894) and still added essentially zero accuracy there. These diagnostics point to plausible constraints. They do not isolate a causal explanation for each rank. [Input reliability and variance](../../stats/class_score/class_score_developmentInputReliability.csv) · [NMF refit stability](../../stats/class_input/class_input_sourceSControlNmfStability.csv)

## Historical Norman evaluation

All families’ predictions and model parameters were committed before opening the expanded outcomes for the 27 previously tested pairs. One release scored the frozen forecasts against 5,916 double-activation cells and 2,425 separate T controls. The co-response ensemble scored **0.5716** versus raw addition **0.6840**, calibrated sum **0.5961**, core ensemble **0.5970** and co-response ridge **0.5776**. Its improvement over the core ensemble was **0.0254**, with a paired interval of **−0.0200 to 0.0716**. Hallmark ranked second at **0.5777**. The original four-program v1 test used these same gene pairs, so this is a historical check of the expanded models. [One-time release](../../stats/class_prior/class_prior_measurement.json) · [Historical ranking](../../stats/class_score/class_score_historicalRankedFamilies.csv) · [Historical plot](../../stats/class_score/class_score_figuresCommonFamilyHistorical.png)

The penalty itself had a small effect. For co-response it improved Norman development MAE by **0.00026** versus the ordinary ensemble. On the 27 pairs, the ordinary ensemble scored **0.5702**, slightly better than the penalized **0.5716**. The family information and ridge correction account for most of the observed gain over addition. [Penalty comparison](../../stats/class_score/class_score_historicalMetrics.csv) · [Expanded native-panel evaluation](panel_plans_familyNativeResults.md)
