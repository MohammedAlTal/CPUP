# Which gene responses depart from addition?

**Predicting a large departure directly improved ranking on Norman. Borrowing evidence from similar partners gave a narrower benefit.** For a specified double, the proposed method ranked genes best among 16 entries on average. When choosing among all gene–pair combinations, a simpler classifier using both singles ranked first. The new method fell behind ridge on the second screen.

[Worked example](../../stats/event_ranks/event_ranks_figuresMethod.png) · [All 16 entries](../../stats/event_ranks/event_ranks_figuresBenchmark.png) · [Second screen](../../stats/event_ranks/event_ranks_figuresTransfer.png) · [CPU Run All](../../books/event_ranks/event_ranks_interactionRetrieval.ipynb) · [Plan before fitting](../model_notes/model_notes_interactionRetrieval.md)

## What the method learns

Suppose the single perturbations change one gene by A and B relative to controls. The observed double changes it by D. The residual is **D − A − B** on the screen's expression scale. A positive residual places the response above addition. A negative one places it below. Either can occur even if the gene remains above control. Each event refers to one measured gene under one pair. We cannot infer a direct regulatory edge or molecular synergy from this label.

Our proposed method learns to rank large residuals directly. For a held-out A+B, we find training doubles A+C and B+C. The more C resembles the other query parent across the measured single profiles, the more weight we give that training double. The model uses the signed mean, magnitude, spread and amount of evidence, with two units of weight on the training-wide gene average. It also sees equal-weight summaries and the two individual profiles. Swapping A and B leaves the scores unchanged.

We train a single boosted classifier on the two directions. The tail boundary is the 96th percentile of absolute training residuals in each outer split. Five inner folds prevent any training pair from contributing to its own residual features. The sum of the two scores ranks the event, and the larger score determines direction. These scores can exceed one and have no probability interpretation. The proposed contribution is the combination of directional prediction, cross-fitted shared-parent summaries and conditioning on the opposite partner. We make no claim of priority for the individual techniques.

![How history is used](../../stats/event_ranks/event_ranks_figuresMethod.png)

## Two ranking questions

The [Ahlmann-Eltze et al. benchmark](https://doi.org/10.1038/s41592-025-02772-6) supplies five overlapping Norman splits. Each uses 62 training doubles and 62 held-out doubles, with 100 singles and 1,000 readout genes. Across splits there are 310 held-out pair appearances and 122 distinct pairs. The benchmark's full-screen boundaries define evaluation labels only. There are 5,035 positives among 124,000 unique gene–pair combinations in the source, with 12,210 positive appearances among 310,000 scored combinations. [Cohort and exact arithmetic](score_notes_publishedBenchmark.md)

**Which events should we prioritize across all pairs?** Our primary metric is average precision (AP) computed over each split's 62,000 scores, then averaged across splits. AP rewards true events near the top throughout the ranking. The proposed model exceeded gene-wise ridge in each split. The mean gain was 0.0523, with a paired resampling range of 0.0094 to 0.1124.

**Given a particular double, which genes should we inspect?** We also compute AP separately within each held-out pair with at least one labeled gene, then average within each split. This gives every such double equal weight. Partner weighting scored 0.4374 and beat the singles-only classifier on all five splits. This is a secondary result. It does not tell us which doubles to select or how to handle pairs with no positives.

| Norman method | Overall AP | Within-pair AP | Hits in first 100 | Recall at 20% FDP |
|---|---:|---:|---:|---:|
| Both singles, no residual history | **0.3594** | 0.4020 | 77.0 | **6.26%** |
| Equal weights on shared parents | 0.3559 | 0.4293 | 70.2 | 3.34% |
| Proposed partner weighting | 0.3531 | **0.4374** | 69.8 | 3.84% |
| Partner weighting with matched support | 0.3513 | 0.4304 | 65.4 | 1.33% |
| Sum classifier | 0.3451 | 0.4053 | 75.0 | 2.87% |
| No change, strongest archived AP | 0.3353 | 0.3872 | 76.4 | 3.71% |
| Gene-wise ridge | 0.3008 | 0.3121 | 78.6 | 5.62% |
| Sum-only ridge | 0.2871 | 0.3000 | **81.0** | 5.12% |
| Archived scGPT | 0.2968 | 0.3482 | 72.8 | 1.00% |
| Archived GEARS | 0.1948 | 0.2892 | 61.8 | 0.41% |

![Full comparison](../../stats/event_ranks/event_ranks_figuresBenchmark.png)

## What a published rank means

We reproduced all 808 coordinates of the eight published Figure 1c recall curves from the [archived predictions](https://doi.org/10.5281/zenodo.16092690) to within 5 × 10⁻¹⁵. The authors reported the recall curves. **CPUP calculated AP, within-pair AP and top-100 counts** on the same observations. At 20% false discovery proportion (FDP), the proposed model ranked fourth among 16 entries, just ahead of the strongest archived result and behind two ridge models and the singles-only classifier. At 50% FDP it trailed no change, 21.64% versus 27.20%. The published comparison therefore depends on the operating point.

FDP is the fraction of selected calls that are false. The published curve interpolates retrospectively using observed labels. For partner weighting, the best complete score threshold satisfying at most 20% FDP gave 3.53% recall, compared with 3.84% by interpolation. Neither number promises error control on future data. AP groups tied scores. Fixed top-100 lists use stable input order, with ties at the cutoff flagged in [split results](../../stats/event_ranks/event_ranks_splits.csv).

Addition assigns zero residual to every response, so it cannot order events. A no-change forecast instead ranks the absolute parent sum. The [v1 panel ensemble](score_notes_v1Test.md), [variance model](score_notes_varianceResults.md) and [SHERLOCK profile comparison](score_notes_benchmarkEligibility.md) answer different questions. We reused the current gene-wise ridge models on identical observations. We did not re-evaluate the v1 holdout or treat its four outputs as 1,000 gene predictions. The public Norman benchmark overlaps previously inspected data.

## What the independent reviews found

- **Simple controls explain much of the gain.** Relative to partner weighting, a classifier without any residual history had 0.0063 higher overall AP. The paired range for partner weighting minus that classifier was −0.0274 to +0.0254. The difference from no change was +0.0178 with a range of −0.0199 to +0.0679. The evidence does not isolate a reliable overall benefit from similarity.
- **Sparse history changes shrinkage.** Both parents had training doubles for 204 of 310 queries, one for 88 and neither for 18. The total similarity weight was below the prior weight of two in 190 queries. We added an exploratory control rescaling the weights to the equal-weight total. Its overall AP was 0.3513. The difference from the proposed estimator was small.
- **A few parents dominate.** Fifteen CEBPA or CEBPE pairs carried 2,311 of 5,035 Norman labels. Excluding these pairs from scoring while keeping the models fixed left AP at 0.2311 for partner weighting, 0.2164 for both singles and 0.1582 for ridge. This does not simulate training on entirely unseen targets.
- **Most hits oppose the parent sum.** Across Norman, 77.8% of positive labels opposed the additive change. The proposed model found 349 true events in 500 top-ranked calls across splits, 333 with the right residual sign. Of those 349 hits, 325 opposed addition and 24 reinforced it. The 100 calls per split covered 14.8 distinct pairs on average, with hits in 13.2. Repeated appearances count separately here.
- **Individual calls can fail.** In split 1, HBG2 under MAPK1 + IKZF3 had a measured residual of +0.210 and was correctly ranked third with a positive sign. The highest call, HBG2 under CEBPE + KLF1, measured only −0.045 and missed the reference boundary. [Inspect the calls](../../stats/event_ranks/event_ranks_top100.csv)

The [paired ranges](../../stats/event_ranks/event_ranks_contrasts.csv) are descriptive 2.5th and 97.5th percentiles from 2,000 resamples of unique pairs. Each draw keeps repeated query appearances together. Predictions stay fixed. Different pairs can share parents, the splits overlap, and the ranges omit training variability. They are unsuitable for an independent replication claim.

## Wessels technical check

We refitted the same method on THP-1 RNA knockdowns, using the frozen 136-pair inventory and five folds. For the 86 held-out pairs with at least 30 cells per array orientation, we asked which responses crossed the training threshold twice with matching sign. The second readout used separate single cells and controls. The first reused the parent measurements supplied to the model. Both orientations come from the same screen. This tests a refitted method under a different measurement rule. It cannot establish transfer of fitted weights between cell types.

| Model | Both orientations agree, AP | Separate second readout, AP |
|---|---:|---:|
| Partner weighting | 0.1320 | 0.0641 |
| Equal weights | 0.1798 | 0.0736 |
| Both singles | 0.1803 | 0.0851 |
| Gene-wise ridge | 0.1797 | 0.0723 |
| Absolute parent product | **0.2102** | 0.1004 |
| No change | 0.1905 | **0.1010** |

Of 86,000 possibilities, 3,609 crossed the first threshold and 1,430 crossed the second. Only 238 agreed in sign above both thresholds, spanning 46 pairs. Another 16 crossed both with opposite signs. Two bootstrap draws lacked a positive in at least one fold, leaving 1,998 valid draws for the joint endpoint. The mean AP difference versus ridge was −0.0476, with a range from −0.1012 to +0.0198.

Eight doubles involving two MED-family targets accounted for 125 of the 238 joint events. An exploratory exclusion of all 19 doubles involving **any** MED-family target gave 0.0944 for partner weighting and 0.0957 for ridge. The input sum correlated −0.736 with the first residual and −0.231 with the separately measured second residual. Because the first calculation subtracts the same input, measurement error alone can generate negative association. This limits biological interpretation. [Counts and source](../assay_notes/assay_notes_wesselsCounts.md) · [Independent arithmetic checks](../../tests/model_tests/model_tests_retrievalMetrics.py)

![Alternative readouts](../../stats/event_ranks/event_ranks_figuresTransfer.png)

## Reproduce and review

Run the [self-contained CPU notebook](../../books/event_ranks/event_ranks_interactionRetrieval.ipynb) or use Python 3.11 or newer from the checkout root.

```sh
python -m pip install -e '.[retrieval]'
cpup-retrieval
cpup-retrieval-figures
```

Both routes refit all local candidates using compact aggregate inputs. The verified archived metrics are supplied for the published methods. To recreate those inputs from source, use `cpup-retrieval --from-archive` with Rscript, curl, the [benchmark archive](score_notes_publishedBenchmark.md) and the local Wessels H5AD described in the [screen audit](../assay_notes/assay_notes_cohortPreflight.md). A full archive replay requires the original local data and is separate from Run All.

[Source and checksums](../../stats/event_ranks/event_ranks_manifest.json) · [Archive verification](../../input/event_ranks/event_ranks_referenceAudit.json) · [Scores](../../stats/event_ranks/event_ranks_summary.csv) · [Recall grid](../../stats/event_ranks/event_ranks_recall.csv) · [Sensitivity checks](../../stats/event_ranks/event_ranks_checks.csv) · [Editable figures](../../stats/event_ranks/README.md) · [Model tests](../../tests/model_tests/model_tests_partnerRanker.py)

For the presentation, lead with the difference between choosing events across pairs and ranking genes within a specified pair. Use the singles-only classifier as the practical Norman reference for the former and keep the weighted model as a hypothesis for the latter. A convincing follow-up would freeze that within-pair question on a fresh screen with separate parent measurements before examining its labels.
