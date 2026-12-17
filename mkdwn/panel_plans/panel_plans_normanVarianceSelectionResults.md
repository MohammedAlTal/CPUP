# Which 70 genes best forecast a Norman double?

The same whole-target comparison is complete in Wessels THP-1 knockdowns. [Side-by-side results and figure](panel_plans_wesselsVarianceSelectionResults.md)

**Variance alone gave the lower average error.** With both gene pools shuffled into equal-sized panels, variance selection scored **0.5358** and co-response center selection scored **0.5406**. Center selection increased mean scaled absolute error by **0.0048 (0.89%)** relative to variance selection. A 95% whole-pair bootstrap interval for *variance minus centers* ran from **−0.0104 to +0.0007**. The comparison supports using variance alone as a simple baseline. The data leave the ordering on new pairs uncertain. [Overall scores](../../stats/ranks_score/ranks_score_overall.csv) · [CPU Run All](../../books/genes_ranks/genes_ranks_normanVarianceSelection.ipynb)

![Mean scaled errors for both selectors and the distribution of within-pair error differences](../../stats/ranks_score/ranks_score_figuresNormanVarianceSelection.png)

Each histogram entry is one pair, averaged over all 32 observed RNA programs, both held-parent contexts and the 499 partitions. Orange marks pairs where variance selection had lower error. [Vector figure](../../stats/ranks_score/ranks_score_figuresNormanVarianceSelection.pdf) · [Pair scores](../../stats/ranks_score/ranks_score_pairScores.csv)

## What changed between the models?

Both models start with the measured RNA response to each single activation and predict 32 program scores in the double. Both use residual ridge, three principal components, and seven shuffled input panels of ten genes. The only experimental change is how the 70 input genes are chosen.

| Selection rule | Information used in each split |
|---|---|
| Highest variance | Take the 70 genes whose RNA shifts vary most across the 104 allowed single activations. |
| Co-response centers | Start from the 500 most variable genes, cluster their standardized response profiles, and take the ten genes closest to each of seven cluster centers. |

The two lists typically shared **21 of 70 genes**, with **18–24** shared across the 70 held targets. All 7,089 candidates passed the prior control filter, and all were distinct from perturbation targets and the 749 marker genes defining the outcomes. Each shuffle used all 70 genes once. Gene-specific random priorities were shared by both models so the comparison used matched assignments. [Registered protocol](panel_plans_normanVarianceSelectionProtocol.md) · [Fold-by-fold overlap](../../stats/genes_ranks/genes_ranks_foldOverlap.csv)

## Which predictions count?

In each split, one target and all its double outcomes were withheld from fitting. Its single RNA profile became an input at prediction. Each of 104 development pairs therefore has two forecasts, one for each possible withheld parent. We took absolute error first, divided by each program’s training-single RMS shift (floor 0.05), and then averaged across the two forecasts and the 32 programs. A score of 0.5 means an average miss of half a program’s reference scale. All 499 shuffles use the same observed outcomes. The historical Norman 27 were outside this comparison. Joung stayed sealed. [Whole-target design](panel_plans_normanWholeTargetProtocol.md)

## How consistent was the difference?

- Variance selection had lower mean error for **57/104 pairs** and **25/32 programs**. G2/M and DNA replication fork showed the largest reductions in error with variance selection. NRF2 antioxidant targets and aminoacyl-tRNA synthetases showed the largest reductions with cluster centers. These program comparisons are descriptive. [Program scores](../../stats/ranks_score/ranks_score_programScores.csv)
- With equal weight per held target, MAE was **0.5532** for variance and **0.5583** for centers. Dropping all pairs containing each target in turn left a difference favoring variance in every case, from **0.0032 to 0.0059**. [Target scores](../../stats/ranks_score/ranks_score_targetScores.csv) · [Target deletions](../../stats/ranks_score/ranks_score_targetDeletions.csv)
- Variance had lower overall error in **344/499** matched shuffles. The middle 95% of shuffle differences spanned **−0.0256 to +0.0157**. This measures sensitivity to panel assignment on fixed RNA outcomes. The headline interval instead resamples the 104 pairs 4,000 times, holding the fitted predictions fixed. Pairs sharing a target can have correlated errors. [Shuffle scores](../../stats/ranks_score/ranks_score_drawScores.csv)

## What does this mean for the project?

The earlier experiment showed that genes placed together by co-response had correlated RNA shifts within their panels. Here a much simpler selection rule produced comparable observed average accuracy despite typically replacing 49 of the 70 input genes. As context, keeping the original co-response panels intact gave **0.5359**, compared with **0.5358** for shuffled high-variance genes. The latter comparison changes both selection and grouping. Forecast accuracy alone gives little reason to prefer cluster centers in this Norman ridge pipeline. Whether the clusters help biological interpretation or transfer to another screen is a separate question. [Earlier grouping experiment](panel_plans_normanGroupingResults.md)

All **3,321,344** shuffled center errors matched the previous experiment exactly. Independent PCA and ridge fits for both selectors reproduced **2,112** sampled endpoint errors to within **1.1 × 10⁻¹⁴**. The notebook rebuilds both fits and their summaries from the archived inputs. [Fit receipt](../../stats/genes_ranks/genes_ranks_selectionManifest.json) · [Variance-selected gene lists](../../stats/genes_ranks/genes_ranks_varianceMarkers.csv.gz) · [Co-response gene lists](../../stats/genes_split/genes_split_memberships.csv.gz)
