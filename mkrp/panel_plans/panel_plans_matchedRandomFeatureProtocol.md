# Do the identities of panel genes improve prediction?

Compare the five original auxiliary panel families with 499 matched random versions of each family. The primary endpoint is the repeatability-penalized ensemble’s mean absolute error. Residual ridge is a secondary check. Use the existing five development folds in each screen, the same 104 Norman and 136 Wessels pairs, and the same 32 RNA outcomes. Fit each screen separately. This experiment uses development outcomes only.

## Random gene assignment

Start from the frozen control-only filter. Remove all 749 outcome-marker genes and retain the original auxiliary panels with at least four remaining genes. The eligible pool has 7,089 genes. In each screen, divide the pool into 128 groups with seven successive median splits, alternating S-control detection and log2(1 + pooled S-control CPM), starting with detection. Sort ties by stable gene ID, split at floor(n/2) and visit the lower child first. Groups contain 55 or 56 genes.

Within each group, uniformly permute the sorted gene IDs. Use the same bijection for all families, all panels and all parent-cell partitions in that screen and draw. Keep the original panel weights and memberships at their reassigned positions. This preserves panel size, number, overlap and gene reuse exactly and approximately matches control expression and detection. A gene can map to itself by chance. Draw 0 retains the biological identities. Use draws 1 through 499 with NumPy SeedSequence([4480, screen, draw]), encoding Norman as 0 and Wessels as 1. Fix the draw count before inspecting any randomized forecast.

## Prediction and inference

Refit the original training-fold projection and models for each draw. Use three family components, the same parent features, model penalties, repeatability measurements and hidden pair outcomes as the [original comparison](panel_plans_familyModelProtocol.md). Average absolute error over the same 32 single-RMS-scaled outcomes and then over whole pairs.

Report the biological error, matched mean and central 95% range across redraws, plus gains over the anchor-only version of the same model and raw addition. Define the biological advantage as mean matched error minus biological error. For each family and screen, count draws with error less than or equal to the biological error. The one-sided probability is (1 + count) / 500. Apply Holm adjustment over the ten ensemble comparisons, and separately over the ten secondary ridge comparisons. Call an advantage supported when the estimated gain is positive and its adjusted probability is at most 0.05.

Alongside the randomization test, report a 95% paired percentile interval for the mean advantage using 4,000 whole-pair resamples within the archived folds (seed 4480), holding the draw bank fixed. Summarize the Monte Carlo standard error of the matched mean. The redraw range describes variation among random memberships. The paired interval describes variation among evaluated combinations conditional on the folds and fitted models. Pairs can share a target. This experiment evaluates predictive value of gene membership under the specified matching rule. It does not test a regulatory mechanism or the value of predicting an entirely new target.
