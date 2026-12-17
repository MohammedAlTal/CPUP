# How many local double perturbations recover cross-screen accuracy?

## Prediction and information budget

Use the existing Norman → Wessels and Wessels → Norman forecasts. In each destination, retain the five existing pair folds, the two disjoint cell orientations, the 30 hidden RNA scores, and scaling by the destination singles. Use glycolysis + G1/S as the primary 13-marker panel and E2F + G2/M as a prespecified sensitivity. A labeled local double supplies the 30 reference RNA outcomes for one gene pair in the destination. For each evaluation double, the model sees the two parent singles and the two scores from its permitted marker panel. The opposite cell half supplies the hidden RNA for scoring. Both views of each evaluation pair stay outside local training. Gene targets may recur across different pairs. No Joung data or historical 27-pair Norman test outcomes enter this experiment. [Transfer design](model_plans_crossScreenTransferProtocol.md) · [Frozen forecasts](../../stats/trans_model/README.md)

## Local training examples

Within each destination fold, hold its evaluation pairs fixed and draw labeled pairs exclusively from the other four folds. Use budgets of 0, 1, 2, 4, 8, 16, 32, 64, and all available pairs. All available means 83–84 in Norman and 108–109 in Wessels, depending on fold. Create 40 uniform random orderings per training pool without replacement, from sorted pair identifiers using NumPy SeedSequence with 4480, destination index (0 Norman, 1 Wessels), fold number, and draw number (0 through 39). Each budget takes a prefix of the same ordering. Keep these examples identical for both panels, both cell orientations, and every model. Archive the orderings.

## Three predictions on each held-out pair

1. **Adapted.** Start from the frozen repeatability-penalized source ensemble. Use the local training pairs to fit a residual ridge correction to its prediction.
2. **Local only.** Start from the sum of the two destination parents' RNA shifts. Fit the identical residual ridge to the identical local training pairs. This model estimates the value of local labels without a trained source predictor.
3. **Raw addition.** Use the sum without learning a correction. This gives the same score at every budget.

Train one correction per program and input orientation. Give both fitted rules the same eleven inputs, comprising three symmetric parent features for each of three programs and the two measured double scores. Scale the RNA by the registered single-response root mean square before constructing features. Center the features and training residuals within the local subset; use those existing units throughout, without recalculating feature spreads on one or two observations. Minimize mean squared residual error plus 0.1 times the sum of squared slopes. The intercept is unpenalized. With one labeled double only the mean offset is estimable. At zero, return the starting forecast. Keep the source fit and ensemble weights frozen for every budget. The previously archived destination-trained ensemble provides a separate reference for the earlier experiment.

## Recovery and uncertainty

Score standardized mean absolute error, averaging the 30 programs and both views within each pair and giving each pair equal weight. Average over the 40 choices of training set. Compare the adapted rule with raw addition, the frozen source, and local-only at every budget.

Define recovery as closing **90% of the error gap** between the frozen source and this experiment's local-only ridge trained on all four eligible folds. The numerical target is full-local error plus 10% of the difference between frozen-source and full-local errors. If the difference is nonpositive, the recovery question is undefined. Report the first tested budget that reaches this target and stays there at all larger tested budgets. A crossing can occur between two measured budgets; do not interpolate it. The percentage is a prespecified working definition of recovery, without a claim of biological equivalence.

Use 4,000 paired resamples of whole evaluation pairs within the original five folds after averaging the 40 training draws for each pair. For each assay and direction, give simultaneous one-sided 95% lower bounds across the tested budgets for the paired margin (target minus adapted error). Report whether a sustained crossing also clears these bounds. Separately show the 10th to 90th percentile of each budget's aggregate errors across the 40 training draws. These describe sensitivity to which doubles are labeled. Bootstrap intervals condition on these screens, fits and folds. Pairs can share component genes. Use one two-panel learning curve for the primary assay and tabulate both assays. [Prior transfer errors](model_plans_crossScreenTransferResults.md)

## Follow-up between 32 and 64 local pairs

The original nine-budget experiment placed the primary assay's first sustained crossing at 64 pairs in both directions. Before fitting the follow-up, add budgets of 40, 48 and 56 as prefixes of the same archived training orders for every outer fold and draw. Keep the same held-out pairs, assays, features, outcomes and raw-addition reference. Verify that the original pair errors reproduce. Recalculate the simultaneous lower bounds over all twelve tested budgets and distinguish the first sustained point estimate from the first sustained crossing supported by those bounds. These three budgets refine the earlier curve in the same development cohorts. [Measured learning curves, including the original nine budgets](../../stats/local_adapt/local_adapt_curves.csv)
