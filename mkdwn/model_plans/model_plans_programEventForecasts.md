# Can we forecast large departures from addition?

All three primary models enriched for unusually large RNA departures in held-out double perturbations. Inspecting the highest-scoring tenth of candidates gave **30–33% precision in Norman** and **59–61% in Wessels**, against event prevalences of **10.7% and 10.8%**. Ridge ranked events best overall in Norman. The three methods were within 0.002 average precision of one another in Wessels. The additional predictive benefit of partner weighting remains uncertain in both screens. [Registered protocol](model_plans_programEventForecastProtocol.md) · [Scores and denominators](../../stats/event_score/event_score_metrics.csv)

![Precision–recall curves for all three methods with observed event prevalence and operating points at the same inspection budget](../../stats/event_score/event_score_figuresProgramEventRecovery.png)

Recall is the fraction of measured events recovered. Precision is the fraction of selected candidates that were events. Dashed lines give measured prevalence. Diamonds give the results of selecting the highest-scoring 10% of candidates in each held fold, rounding up. [Print figure](../../stats/event_score/event_score_figuresProgramEventRecovery.pdf) · [CPU Run All notebook](../../books/event_score/event_score_programEventForecasts.ipynb)

## What was predicted?

Each candidate is one gene pair and one of 32 shared RNA programs. We subtracted the two measured single shifts from the observed double shift on the mean-marker log₂ RNA scale. For each program, the four training folds supplied the 90th percentile of the absolute difference. A held-out response crossing that cutoff in either direction counted as a large departure. Ground truth comprised 357 events in 3,328 Norman candidates and 471 in 4,352 Wessels candidates. Event status is relative to each program’s training distribution. [Fold-specific cutoffs](../../stats/event_score/event_score_thresholds.csv)

Each pair appeared in one held-out fold, and its singles were available as inputs. We refitted the calibrated sum and three-feature ridge on the other folds. Both ranked the expected magnitude of the departure relative to the corresponding training cutoff. The third method used a classifier trained on above- and below-addition events. It weighted training pairs sharing a parent according to how similar the other parent’s single-response profile was across the 32 programs. Five inner pair partitions kept each training pair out of its own history. [Implementation](../../codes/event_score/event_score_fitEventFold.py) · [Every out-of-fold score and call](../../stats/event_score/event_score_predictions.csv.gz)

## Equal-budget recovery

| Screen | Model | Average precision | Hits / calls | Precision | Recall | Sign-correct recall above / below |
|---|---|---:|---:|---:|---:|---:|
| Norman | Calibrated addition | 0.2875 | 102 / 336 | 30.4% | 28.6% | 41.7% / 12.4% |
| Norman | Ridge | 0.3045 | 110 / 336 | 32.7% | 30.8% | 43.3% / 14.7% |
| Norman | Partner weighting | 0.2785 | 100 / 336 | 29.8% | 28.0% | 43.9% / 8.8% |
| Wessels | Calibrated addition | 0.6591 | 264 / 438 | 60.3% | 56.1% | 60.0% / 31.8% |
| Wessels | Ridge | 0.6573 | 260 / 438 | 59.4% | 55.2% | 60.5% / 22.7% |
| Wessels | Partner weighting | 0.6582 | 267 / 438 | 61.0% | 56.7% | 59.5% / 39.4% |

Average precision summarizes the complete ranking. Precision and recall use the fixed inspection budget and accept a true event of either sign. The last column also requires the predicted sign to match. Norman had **187 above** and **170 below** addition. Wessels had **405 above** and **66 below**. The higher Wessels recovery therefore concerns a different distribution of responses as well as different targets, assay and cell line. [Per-fold scores](../../stats/event_score/event_score_foldScores.csv) · [Program-level descriptive scores](../../stats/event_score/event_score_programScores.csv)

## Did similar partners help?

Partner weighting minus ridge in pooled average precision was **−0.0260** in Norman (95% paired interval **−0.0816 to +0.0402**) and **+0.0009** in Wessels (**−0.0289 to +0.0373**). The same classifier using equal weights for shared parents scored 0.2919 and 0.6564. Using partner similarity in place of equal weights changed AP by **−0.0133** (−0.0410 to +0.0192) and **+0.0018** (−0.0173 to +0.0253). The intervals use 2,000 whole-pair bootstrap draws holding the predictions fixed. Pairs sharing parents may have correlated errors. [Paired comparisons](../../stats/event_score/event_score_contrasts.csv)

For the secondary question of which program to inspect *within an event-positive pair*, partner weighting scored 0.3882 versus ridge’s 0.3823 in Norman (71 pairs), and 0.6883 versus 0.6768 in Wessels (110 pairs). Giving equal weights to shared parents scored 0.3854 and 0.6900. Scoring after omission of every pair involving a given target left the overall partner-minus-ridge AP difference between −0.0436 and −0.0129 in Norman, and between −0.0159 and +0.0142 in Wessels. [Target omissions](../../stats/event_score/event_score_targetDeletions.csv)

## How repeatable are the RNA labels?

In the first archived cell partition, **190 of 357** full-data Norman events and **265 of 471** Wessels events exceeded the same cutoff in both cell halves with the original sign. With a technical near-addition band of ±log₂(1.20), both halves were inside the band and the training estimate of technical resolution met the margin in **2,697/3,328 Norman** and **789/4,352 Wessels** cases. These values describe precision of the RNA measurement. Functional equivalence or a regulatory mechanism would require independent biological evidence. [All ten partitions](../../stats/event_check/event_check_eventRepeatability.csv) · [Margin sensitivities](../../stats/event_check/event_check_nearAdditionBands.csv)

Both regression forecasts agreed with the archived anchor-only model outputs to within 5 × 10⁻¹² on all 7,680 pair–programs. Every Norman event label agreed with the previous program-level analysis. Joung remained sealed. [Earlier Norman check](model_plans_normanShallowTree.md)
