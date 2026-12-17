# V1 amendment before final evaluation

**Decision recorded on December 7, 2026.** Mohammed authorized this amendment after Chunni’s review. The four-program development comparison between addition and ridge was already known (standardized MAE 0.524 and 0.453). When this decision was recorded, the 27 test-pair RNA responses and their T-control reference had never been scored. The earlier draft described the penalty as a candidate. Its promotion is a development-stage decision.

## Method and primary comparison

Retain the signed four primary programs, all 131 pair assignments, fixed single-response scales, five development folds, disjoint S/D/T controls, and the seven original predictors. Add an eighth predictor that changes only the criterion for choosing the four program-specific blend weights. The primary method comparison is the ordinary program-specific ensemble versus the otherwise identical repeatability-penalized ensemble. Also report the comparison with addition, calibrated addition, unblended ridge and shared weighting, even if a simpler model wins. [Original weights](../model_notes/model_notes_mixingWeights.md) · [Original candidate](../model_notes/model_notes_repeatabilityPenalty.md)

Use splits 4500–4509 of the parent singles and S controls. For each pair, program and split, pass both half-sample inputs through the same fitted ridge expert. For a trial blend weight, subtract the two resulting forecasts in standardized program units. Average the squared discrepancies over the ten splits, sum over pairs, and add one quarter of that sum to the ordinary program-weight objective. Keep the shared weight, pooling strength, ridge penalty and weight bounds fixed as previously defined. The identical unpenalized fit uses coefficient zero. A positive difference in paired absolute error (ordinary minus penalized) favors the extension.

## Development and freeze

For a development performance estimate, reserve each outer fold and learn the blend weights from inner out-of-fold corrections on the remaining four folds, using those same remaining fold labels in turn. Estimate the calibrated-addition slope on the outer training pairs only. For the final models, estimate weights from all 104 development pairs’ five-fold corrections and refit the four ridge experts on all development pairs. Save every model parameter and all eight predictions for all 27 held-out pairs before measuring test RNA.

## Program relationships

Use the six unordered pairs of the four fixed programs. Compare Spearman correlations across the same gene pairs in measured RNA and in forecasts from addition, ridge, the ordinary blend and the penalized blend. Present the 104 out-of-fold development pairs and the 27 held-out pairs separately. Report all six relationships, flag any undefined correlation, and use matched scales. These undirected correlations describe which programs respond together across gene activations. Prediction of a causal direction would require separate evidence.

## Locked readout

Measure all 27 pairs in one batch against the frozen T controls using the original lane-weighted score and pseudocount. Use the same measurements for all eight predictors. Rank them by mean absolute error divided by the fixed single-response scale, averaging programs equally per pair and then weighting pairs equally. Report native errors by program, paired wins and losses, 2,000 paired bootstrap resamples (seed 4482), and sensitivity to dropping all pairs sharing one parent. The bootstrap summaries describe this screen; different pairs may share parents and a control pool. Archive the frozen forecasts, the measured labels and the single evaluation. The outside-panel and embedding experiments can use this release as a reference. [Scoring rule](../panel_notes/panel_notes_responseScoring.md) · [Evaluation design](score_notes_metricsAndFigures.md)
