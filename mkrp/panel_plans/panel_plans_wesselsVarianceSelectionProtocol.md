# Does high variance select predictive genes in Wessels knockdowns?

Apply the [Norman gene-selection comparison](panel_plans_normanVarianceSelectionProtocol.md) to Wessels with the same gene and model budgets. Fit each screen separately. Use the archived Norman scores for the figure. Include all 136 eligible Wessels development pairs, 24 held parents, and 32 common RNA outcomes. Keep the historical Norman test and Joung outside the analysis.

## Hold out one parent at a time

For each of the 24 targets, withhold its single profile from discovery, RNA scaling, PCA and all fitting. Train on the 117–135 doubles that omit it. At prediction time use the RNA responses of both measured singles to forecast the held target’s 1–19 pairs. CD14 and ATXN7L3 have supported single measurements and no eligible doubles. As in Norman, include such singles in the discovery and RNA scaling pool, and fit PCA only on the parents of training doubles. The archived five-fold labels identify pairs for reconciliation. The 24 held-target splits determine training here.

Use the existing full, lane-matched Wessels single shifts (S controls) and paired RNA shifts (D controls), pooled over eligible guide orders. Each pair is one outcome observed under two different parent holdouts. [Wessels measurement and eligibility](../extra_notes/extra_notes_wesselsRankLinkProtocol.md)

## Select 70 genes twice in each split

Use the 7,089 shared control-qualified genes after excluding direct perturbation targets and all 749 genes defining the 32 outcomes. Using only the other 25 single profiles, take the 70 genes with the highest population variance, breaking ties by stable ID. For the second rule, apply the Norman algorithm to the 500 highest-variance genes. Center each gene’s profile and normalize it to unit length. Run Lloyd k-means with seven centers, ten initializations and seed 4480, retaining the ten genes closest to each center. A discovery-only feasibility check found at least 25 candidates in each of the 168 clusters. Archive both lists and their overlap.

Shuffle each pool into seven panels of ten using the same 499 gene-priority vectors across rules and splits. Refit the original three-component training-parent projection, the sum, absolute difference and product features, and the residual ridge with penalty 0.1 for every assignment. Give the held target’s own single RNA profile to the fitted predictor only when forming the test inputs. [Norman shuffle and model](panel_plans_normanVarianceSelectionProtocol.md)

## Compare on the same outcomes

For each selector, calculate the absolute error in each of the 272 held-parent forecasts for each of 32 programs, scaled by the RMS program shift across that split’s permitted singles (floor 0.05). Average over the two contexts of each pair, programs, draws and the 136 unique pairs with equal weights. Primary difference is variance-selected MAE minus center-selected MAE. Negative values favor variance. Report both absolute errors and the difference.

Compute the descriptive 95% paired interval exactly as in Norman. First average within each unique pair, then resample the 136 sorted unique pairs uniformly with replacement 4,000 times with NumPy default_rng(4480). Also score with equal weight per held target, remove all scored pairs incident to each target in turn, and report per-program and per-shuffle contrasts. The interval conditions on the trained models and the observed screen. Pairs can share parents and the 499 partitions reuse the same observations. A difference near zero with an interval spanning zero supplies no formal equivalence or noninferiority result. Interpret changes within each screen; scales, targets, RNA coverage, cell lines and perturbation design differ across screens.
