# Which 70 genes forecast knockdown pairs in Wessels?

**Genes near co-response cluster centers gave a small advantage in Wessels.** They reduced mean scaled absolute error by **1.32%** relative to the 70 highest-variance genes, from 0.4285 to 0.4229. Center selection had lower average error for 81 of 136 knockdown pairs and 28 of 32 RNA programs. In Norman, variance alone had slightly lower average error and the paired interval included zero. [Comparison table](../../stats/ranks_knock/ranks_knock_screenComparison.csv) · [Registered Wessels design](panel_plans_wesselsVarianceSelectionProtocol.md)

![Mean prediction errors and within-screen paired differences for variance and center-selected genes](../../stats/ranks_knock/ranks_knock_figuresNormanWesselsGeneSelection.png)

| Screen | Pairs / held targets | Variance MAE | Centers MAE | Variance minus centers (95% whole-pair interval) |
|---|---:|---:|---:|---:|
| Norman K562 activation | 104 / 70 | 0.5358 | 0.5406 | −0.0048 (−0.0104 to +0.0007) |
| Wessels THP-1 knockdown | 136 / 24 | 0.4285 | 0.4229 | +0.0057 (+0.0020 to +0.0093) |

Lower MAE means a closer forecast of the measured double. A positive difference favors the centers. Intervals resample whole pairs 4,000 times after averaging their two forecasts. They condition on the fitted models and observed screen. Some pairs share parents. Read the difference within each screen, since each uses its own RNA scales and targets. [Vector figure](../../stats/ranks_knock/ranks_knock_figuresNormanWesselsGeneSelection.pdf) · [CPU Run All notebook](../../books/genes_ranks/genes_ranks_wesselsVarianceSelection.ipynb)

## What is being tested?

When a new target’s single-knockdown RNA profile is available, can it help forecast a double containing that target? We withheld one target at a time from all gene selection, model fitting and scale estimation. The Wessels split used the other 25 single knockdowns for discovery and the 117–135 doubles omitting the held target for training. Each of the 136 eligible pairs was forecast once per held parent. Its RNA measurements were pooled across available guide orders. The ground truth was its measured shift in each of the same 32 programs used in Norman. [Wessels measurements](../extra_notes/extra_notes_wesselsRankLinkProtocol.md) · [Cohort and fit receipt](../../stats/knock_ranks/knock_ranks_selectionManifest.json)

One rule took the 70 genes with the greatest variance in RNA shifts across the permitted singles. The other took ten representatives from each of seven different response patterns among the top 500 variable genes. The candidates excluded all direct perturbation targets and the 749 markers of the outcomes. We shuffled both pools into seven groups of ten using the same 499 assignments, and refitted the same PCA and ridge procedure each time. This compares the choice of genes with their original grouping removed. [Norman comparison](panel_plans_normanVarianceSelectionResults.md) · [Wessels variance markers](../../stats/knock_ranks/knock_ranks_varianceMarkers.csv.gz) · [Wessels center markers](../../stats/knock_ranks/knock_ranks_centerMarkers.csv.gz)

## What varied across pairs, programs and screens?

- The two Wessels lists shared a median of **2 of 70** genes per held target (range **0–3**), compared with **21** in Norman (**18–24**). The highest-variance genes and the genes typical of each cluster captured substantially different inputs in Wessels. The design cannot attribute the change in predictive performance to knockdown specifically. The screens also differ in cell line, set of perturbed targets and number of discovery singles. [Wessels overlap](../../stats/knock_ranks/knock_ranks_foldOverlap.csv) · [Norman overlap](../../stats/genes_ranks/genes_ranks_foldOverlap.csv)
- Centers preserved their Wessels advantage with equal weight per target (**0.4363 vs. 0.4438**). Removing all pairs involving any one parent from scoring left a center advantage of **0.0040–0.0077**. Centers did better in **385/499** shuffles. These draws reuse the same biological observations. [Target weighting](../../stats/ranks_knock/ranks_knock_overall.csv) · [Target deletions](../../stats/ranks_knock/ranks_knock_targetDeletions.csv) · [Shuffle scores](../../stats/ranks_knock/ranks_knock_drawScores.csv)
- Aminoacyl-tRNA synthetases and HR/Fanconi repair had the largest error reductions with center selection. Translation initiation/elongation and the unfolded protein response favored variance selection. These exploratory comparisons describe which RNA outcomes were easier to predict with each pool. [Program scores](../../stats/ranks_knock/ranks_knock_programScores.csv) · [Pair scores](../../stats/ranks_knock/ranks_knock_pairScores.csv)

An independent implementation reconstructed both gene lists for all 24 holdouts from archived single and control counts, then reproduced 3,840 sampled endpoint errors to within 10⁻¹⁴. Joung stayed sealed. [Verification code](../../codes/genes_ranks/genes_ranks_verifySelectionFits.py)
