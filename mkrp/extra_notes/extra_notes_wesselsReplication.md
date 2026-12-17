# What carries from K562 activation to THP-1 knockdown?

The shared 32-program rank and network replication is complete. The report covers all 136 Wessels pairs, a matched 86-pair guide-order check and the 29 prespecified Norman links. [Results and figures](extra_notes_wesselsRankLinkResults.md) · [Frozen rules](extra_notes_wesselsRankLinkProtocol.md)

The two eligible-pair inventories contain 73 and 24 distinct parent gene symbols respectively. They share zero recorded parent symbols. The common unit across screens is the response of an identically measured process to its screen’s perturbations. Wessels supplies 136 eligible pairs; 86 have adequate cells in both guide orders for a separate technical check. In the historical four-program analysis, refitted ridge reduced standardized error from 0.7066 to 0.4111. It used two shared and two THP-1-specific programs. [Frozen Norman pairs](../../stats/pairs_split/pairs_split_pairs.csv) · [Frozen Wessels pairs](../../stats/knock_fixed/knock_fixed_pairs.csv) · [Historical result](../score_notes/score_notes_wesselsReplication.md)

## Three evaluations

| Evaluation | Features, endpoint and interpretation |
|---|---|
| Measurement | Use the new shared marker list and the same sign and units on both screens. Show control coverage, typical shifts, split-half agreement, cells per condition and marker dominance separately. |
| Refit in THP-1 | Repeat the chosen model and perturbation-level folds within Wessels. This estimates whether the modeling procedure works under knockdown with new coefficients. |
| Frozen transfer | Apply a specified K562 fit to matching shared endpoints with a prespecified scaling rule for THP-1. Score this separately from refit. Signs of biological shifts need not reverse simply because the intervention mode changes. |

## Explain heterogeneity

For each program report error versus calibrated addition, signal relative to technical variability, guide-order agreement for the eligible subset and uncertainty. Compare native and normalized effects. Candidate explanations include sparse or nonspecific markers, broader response ranges among the targeted genes, a strong cell-state shift, high measurement noise, or a relevant lineage-specific process. Show a diagnostic that can contradict each explanation. Differences in perturbation targets, cell lineage and technology are confounded between these two screens.

Use both guide orders for the ordinary matched analysis and preserve their labels for the crossed check. Reuse the same partitions of each parent single across all pairs containing that gene. Distinct guide orders provide a technical comparison within one screen. Carry promising claims into an independent biological dataset with documented context.

[Planning index](../README.md) · [Primary Wessels study](https://www.nature.com/articles/s41592-022-01705-x) · [Shared program decisions](../panel_plans/panel_plans_sharedProgramReview.md)
