# Can one screen predict hidden RNA programs in the other?

## Task and information budget

Train in the 104 Norman K562 double activations and predict the 136 Wessels THP-1 double knockdowns. Reverse the roles in a separate run. There are no shared target symbols among the 105 and 26 single perturbations and no shared gene pairs in these cohorts. Compare the two frozen 13-marker assays, E2F + G2/M and glycolysis + G1/S, with a common parent-only model. Use the 30 previously fixed hidden RNA programs, the same separate cell and D-control halves as the main rotation experiment, and the previously fixed six biological groups. Joung and the historical 27 Norman pairs are excluded. [Assays and target definitions](model_plans_panelRotationProtocol.md)

For each direction a model can use all source training pairs, their parent singles, their measured and hidden RNA, and the original five source folds. At prediction time it can use destination single perturbations and the two permitted destination double scores. No destination hidden double measurements enter fitting, calibration, model or panel choice. Fit A-to-B and B-to-A source orientations separately and apply each to the corresponding destination orientation. A guide or perturbation can increase or decrease any biological response. Preserve the measured signs.

## Prediction

Use the same nine symmetric parental features, addition, the frozen 0.1 residual ridge and the repeatability-penalized ensemble with penalty 0.25. Fit per-program coefficients and feature standardization on the source. Estimate the source ensemble weights from five-fold out-of-fold corrections and the ten parent-cell splits, then refit the full-source ridge. Freeze two forecast files, one for each direction, before scoring. Keep raw addition and the source-fitted calibrated sum as benchmarks.

The primary analysis expresses RNA for each program in units of that screen's parent-single RMS (floor 0.05), using only singles to determine destination units. Convert source predictions back to native destination log2 RNA units with the destination single-response scale. In a sensitivity run, map destination inputs and outputs with source singles scales throughout. Use the same destination scale when calculating accuracy in both cases. Report whether the findings depend on this limited harmonization.

## Evaluation

Compare transferred and archived destination-trained predictions on identical destination pair–program–cell views. The local comparator uses the destination's five-fold out-of-fold predictions with the same inputs. Source training uses all source pairs. Consequently, gaps also reflect training cohort size and target composition. Comparing the two directions tests joint changes in cell line, perturbation technology, targets and screen. Previous experiments informed panel choice in both development cohorts.

Calculate standardized MAE first within each whole destination pair, averaging both orientations and endpoints. Within a group give endpoints equal weight. The overall estimate gives equal weight to all 30 programs. The ensemble is primary, with ridge and both additive controls reported. A clean heatmap should answer two different questions for each assay and group:

1. How much does the destination panel measurement reduce error compared with the transferred parent-only model?
2. How much higher or lower is its error than fitting the same assayed model in the destination screen?

Also compare each transferred model with raw addition, compare E2F directly with the original panel, and report the sign of the average prediction error. Report paired percentile intervals from 4,000 whole-pair resamples for absolute MAE differences, conditional on the trained models. Include a leave-one-parent-out evaluation sensitivity on the overall estimates. Identify favorable group point estimates in the context of both panel gain and proximity to local accuracy. A small observed gap by itself does not establish equivalence. Group comparisons are descriptive.

[Within-screen rotation results](model_plans_panelRotationResults.md) · [Wessels reciprocal-guide result](model_plans_reciprocalPanelResults.md)
