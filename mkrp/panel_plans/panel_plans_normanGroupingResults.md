# How much does grouping the selected genes help?

**The selected genes retained most of their predictive value after shuffling.** Co-response grouping lowered ridge error by **0.87%** relative to the average of 499 random partitions of the exact same genes. **114 of 499** shuffles performed as well or better (one-sided P = 0.230). The test leaves the additional predictive benefit of the particular grouping uncertain. [Frozen protocol](panel_plans_normanGroupingProtocol.md) · [Scores](../../stats/genes_score/genes_score_overall.csv)

![Whole-target prediction error for the original co-response grouping and both random controls](../../stats/genes_score/genes_score_figuresNormanGroupingControl.png)

Each curve gives the fraction of random designs at or below a given error. Lower error is better. The vertical line shows the co-response ridge model. Both references use exactly the same 104 Norman pairs and 32 scored RNA programs. [Vector figure](../../stats/genes_score/genes_score_figuresNormanGroupingControl.svg) · [Run All notebook](../../books/genes_ranks/genes_ranks_normanGroupingControl.ipynb)

| Auxiliary inputs | Pair-weighted mean scaled error | Gain from using the original grouping instead | Random fits as good as original |
|---|---:|---:|---:|
| Selected genes in their original co-response panels | 0.5359 | Reference | — |
| Same selected genes redistributed among panels | 0.5406 | 0.87% | 114 / 499 |
| Other genes matched for basal expression and detection | 0.5626 | 4.76% | 1 / 499 |

The mean shuffled design retained **82.4% of the original absolute error reduction** against the other-gene benchmark: (0.56265 − 0.54058) / (0.56265 − 0.53586). This compares three observed mean errors. The pool itself was selected using response variation and proximity to co-response cluster centers, so these results cannot apportion biological effects between those selection steps. [Prior whole-target comparison](panel_plans_normanWholeTargetResults.md)

## Did the shuffle change what we intended?

In each of 70 whole-target splits, the input pool stayed fixed at 70 genes originally selected without the held single. Every shuffle reassigned those same genes once each to seven groups of ten. Each gene retained its measured RNA response, and averaging the seven panel scores reproduced the same pooled signal in every assignment (maximum numerical difference below 10⁻¹⁵). The mean gene–gene correlation within a panel, measured only across the 104 training singles, fell from **0.530** in the co-response panels to **0.083** after shuffling. The grouping therefore captured coordinated RNA responses even though it added little forecast accuracy with the three-component ridge model. [Coherence check](../../stats/genes_score/genes_score_coherenceCheck.json) · [Per-draw correlation](../../stats/genes_score/genes_score_coherenceByDraw.csv)

## How stable was the forecast comparison?

With equal weight per held target, original versus shuffled error was **0.5578 vs. 0.5583**, a **0.09%** reduction (P = 0.488). The original design had lower average error for 42 of 70 targets and 21 of 32 outcomes. Removing all scored pairs involving each target in turn gave improvements from **0.49%** without UBASH3B pairs to **1.48%** without CEBPE pairs. These are sensitivity checks on the same data. [Target scores](../../stats/genes_score/genes_score_targetScores.csv) · [Target deletions](../../stats/genes_score/genes_score_targetDeletions.csv) · [Program scores](../../stats/genes_score/genes_score_programScores.csv)

Each assignment refitted the training-parent PCA and the original ridge coefficients. The unshuffled replay exactly reproduced the archived scores for all 208 held-target predictions across 32 programs. An independent sklearn calculation reproduced 1,056 endpoint errors to within 10⁻¹³. This experiment used only Norman development pairs. Joung remained sealed. [Fit receipt](../../stats/genes_group/genes_group_groupingManifest.json) · [Project results review](../study_notes/study_notes_findings.md)

The follow-up changes which genes are selected while applying the same random grouping rule to both pools. [Variance-only versus co-response center selection](panel_plans_normanVarianceSelectionResults.md)
