# Does variance alone select equally predictive genes in Norman?

Compare two rules for selecting 70 genes from the same 7,089 control-qualified candidates. Freeze the comparison before fitting. Use the existing 70 whole-target splits of the 104 Norman development pairs and the same 32 RNA outcomes. Joung and the historical Norman test set are outside the input list. [Whole-target design](panel_plans_normanWholeTargetProtocol.md)

## Select and shuffle

For each held target, use the full single-activation RNA shifts of the other 104 targets. One selector takes the 70 highest population variances across those singles, breaking ties by stable gene ID. The other uses the archived 70 genes nearest seven co-response cluster centers, ten per center, selected from the 500 most variable candidates in that split. Both exclude direct perturbation targets and the 749 genes used to measure the outcomes. Record the overlap for every split.

For each selector and split, order its genes by the same archived gene-specific random priorities for each of draws 1 to 499. Divide the ordered genes into seven panels of ten and calculate mean RNA shifts. Each partition uses each selected gene exactly once. The same gene receives the same priority under both rules and across splits. The original cluster memberships are used only to identify the center-selected pool. [Shuffle algorithm and seeds](panel_plans_normanGroupingProtocol.md)

## Fit on the same examples

For each partition and held target, refit the original three-component PCA on the parents of training doubles. Use the original residual ridge with penalty 0.1, the same training-only feature standardization, the same RNA scales, and the same parent sum, absolute difference and product features. Exclude every double containing the held target from training. Its single RNA profile is available when forecasting its pairs. Check the shuffled center scores for every draw against the previous experiment.

## Compare errors

Primary metric: mean scaled absolute error (MAE), weighted equally across the 32 outcomes and 104 unique pairs. Take the absolute error in each held-parent context before averaging the two contexts. Average over the 499 partitions for each selector. Subtract center-selected MAE from variance-selected MAE, so a positive difference favors the centers. Report the reduction as a percentage of variance-selected MAE.

For a descriptive interval, average the paired difference within each unique pair over contexts, outcomes and draws. Resample the 104 whole pairs uniformly with replacement 4,000 times with NumPy default_rng(4480) and report the 2.5th and 97.5th percentiles of the mean difference. This conditions on the fitted models and the observed screen. Pairs can share targets. Report a sensitivity giving equal weight to the 70 targets and another deleting all pairs incident to each target from scoring. Report per-program differences descriptively.

Show the variation and frequency of wins across matched partitions as sensitivity to how panel members were assigned. The 499 assignments reuse the same RNA outcomes and cannot establish biological replication. The comparison estimates the predictive value of these two gene-selection recipes under randomized grouping in Norman.
