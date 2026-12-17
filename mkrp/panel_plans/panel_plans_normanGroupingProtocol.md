# Does organizing the same genes by co-response improve prediction?

Use the archived Norman whole-target experiment: 70 held targets, 104 development pairs, 32 RNA outcomes and two held-target predictions per pair. In each target split, keep the exact 70 selected genes from its seven disjoint panels of ten. These memberships were discovered from the other 104 single activations. Keep the target’s single profile exclusively for prediction, and exclude all incident double outcomes from training. [Whole-target design](panel_plans_normanWholeTargetProtocol.md)

## Within-gene control

Draw 0 uses the frozen biological groupings. For draws 1 through 499, generate a vector of priorities on the 7,089 eligible genes sorted by stable ID, using NumPy default_rng(SeedSequence([4480, 20261216, draw])).permutation(7089). Assign the entries to the sorted genes as their priorities. Within each target split order **only its 70 selected genes** by those priorities and put consecutive groups of ten into seven panels. Each gene occurs exactly once in every draw. The priorities for a given gene and draw are common across folds. Every balanced partition of a fold's genes is equally likely under this control.

Score the same seven panel means and refit the original three training-parent principal components and residual ridge in each assignment. Use the original training pairs, withheld outcomes, fold-specific RNA scales and ridge penalty of 0.1. Check the identity predictions and losses against the previous fit. Verify that the pooled mean across the seven panels is invariant and report mean within-panel Pearson correlation of gene responses on the **training singles only**, averaging gene pairs within panels, then panels and target folds. This is a check that shuffling disrupts the intended grouping.

## What counts as evidence?

Use the original pair-balanced mean scaled absolute error. Take both absolute errors separately per pair, then average the two errors and the 32 outcomes. Compare the biological score with the distribution of the 499 new shuffled scores. Report the biological and mean shuffled errors, percent error reduction relative to the shuffled mean, central 95% range across shuffles, count of shuffles as good as or better, and one-sided P = (1 + count) / 500. A positive reduction with P ≤ 0.05 supports the primary comparison. Check equal target weighting and deletion of each target's incident pairs from scoring as sensitivities. Target and program contrasts are descriptive.

Show the previous random-gene comparison on the same outcomes beside this control. The new contrast conditions on the previously selected marker pool, including selection of genes near a cluster center. It tests the predictive value of their assignment to panels with the existing three-component model. The controls do not establish independent effects of gene selection and grouping or a regulatory mechanism. Keep Joung and the historical Norman 27 outside this analysis.
