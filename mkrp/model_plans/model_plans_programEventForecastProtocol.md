# Forecasting large departures in 32 RNA programs

Use the frozen five pair folds separately in Norman (104 development pairs) and Wessels (136 pairs). Every pair has two measured parent singles and 32 measured double RNA shifts. Known parent singles are available at prediction. Only other folds’ double outcomes may enter training, history and threshold selection. Keep the historical 27 and Joung outside this experiment.

## Define an event

For each pair and program subtract the two parent log₂ RNA shifts from the observed double shift. For each program, take the 90th percentile of absolute residuals on the four training folds using linear interpolation. An event exceeds that cutoff strictly in either direction. Apply the cutoff unchanged to the fifth fold. Record cutoff, sign, pair and training size. This is a screen-relative large RNA response. Calling a molecular interaction or biological equivalence requires different evidence.

## Compare forecasts

1. Fit the existing calibrated additive forecast, learned from the parent sum. Fit the original independent program ridge on parent sum, absolute difference and product. Use the archived penalty of 0.1 on standardized correction features. Rank by absolute predicted departure from raw addition divided by the training cutoff; predict the sign of that departure.
2. Adapt the existing partner-weighted bidirectional event classifier to 32 program readouts. Scale single responses by each program’s single-response RMS, floored at 0.05. Borrow residuals from training doubles sharing a parent using the opposite single’s cosine similarity and two units of prior weight. Cross-fit history features in five inner pair partitions with seed 4551. Use the existing boosted classifier settings, trained on positive and negative directional labels using the program-specific training cutoff. Sum its two directional scores for ranking and take the stronger direction as its sign.
3. Use the same classifier with singles alone and with equal rather than similarity weights on shared-parent history as secondary ablations. Use the same folds, labels, scoring and tuning restrictions for all fits. [Existing gene-level method](../score_notes/score_notes_interactionRetrieval.md)

## Assess retrieval

Primary ranking metric is pooled out-of-fold average precision (AP) within each screen. Show observed prevalence as the reference and report AP per fold. For an equal review budget call the top ceiling of 10% of pair–programs within each held fold, using scores alone and breaking ties by canonical pair then program ID. Report precision, recall, predicted and observed counts. Also report sign-correct recalls separately for above and below addition, within-event-positive-pair AP and program-level descriptive results. Bootstrap complete pairs in fixed predictions with seed 4480, at least 2,000 resamples, for AP contrasts. Omit all scored pairs incident to each target in turn as a sensitivity. A pair can share parents with other pairs.

## Check the RNA labels

Use the first archived independent cell split in each screen (and the other nine partitions as sensitivity). Recompute residuals in each half from the half-specific double and parent singles. Apply the registered full-training cutoffs when checking whether the same pair–program passes in both halves with the same sign. Also count full calls, an A-only discovery confirmed in B, and the reverse. As an operational near-addition check, use a symmetric log₂ margin of log₂(1.20) for a 1.2-fold discrepancy, with 1.1- and 1.3-fold sensitivities. Require both halves inside the band and report the training-fold technical resolution, the 90th percentile of half the absolute A–B difference. This measures agreement of RNA readouts and cannot supply a functional equivalence margin. Make no new program-level mechanistic nominations from a descriptive rank.
