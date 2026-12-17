# Do the same program departures recur under knockdown?

**Some programs showed repeatable departures in both screens. None of the 29 Norman program links met the same rule in Wessels.** In 136 Wessels double knockdowns, 109 pair–program responses exceeded the four pooled cutoffs. Of those, 38 passed again in both cell halves, spanning 16 gene pairs and 17 programs. Thirty-six were above the additive expectation and two were below. [32-program comparison](../../stats/knock_check/knock_check_rankComparison.csv) · [29-link comparison](../../stats/knock_check/knock_check_linkComparison.csv)

The four responses that passed in at least eight cell allocations now have a marker-by-marker guide-order analysis. [MED16 + MED24 and MED22 + MED24 follow-up](extra_notes_mediatorMarkerResults.md)

![Norman's 29 reference links and the same programs measured under Wessels knockdown](../../stats/knock_check/knock_check_figuresNormanWesselsNetworks.png)

*Each circle represents one of the 13 RNA programs incident to the 29 Norman links. Node color identifies a program family, and the panel identifies the cell line. The straight lines are undirected correlations. Positive links are solid and negative links are dashed. Weaker links are thinner and more transparent. The same node coordinates are used for both screens. The right panel shows which of the prespecified Norman links qualified under knockdown.* [Vector network](../../stats/knock_check/knock_check_figuresNormanWesselsNetworks.svg) · [Editable node coordinates](../../stats/knock_check/knock_check_figuresNetworkNodeCoordinates.csv)

In the 29-link Norman network, the new straight-line layout has eight crossings between edges with different endpoints, down from 25. The smallest crossing angle increased from 30° to 60°. Lower opacity gives weaker associations less visual weight. Controlled graph-reading studies motivated both choices. [Purchase, graph drawing aesthetics](https://www.sciencedirect.com/science/article/abs/pii/S0953543800000321) · [Misue and Wang, edge opacity](https://pubmed.ncbi.nlm.nih.gov/42490279/)

## Programs under knockdown

| Wessels rank | Program | Wessels above / below (136 tested) | Norman above / below (104 tested) | Norman rank |
|---:|---|---:|---:|---:|
| 1 | Condensin and cohesin | 4 / 0 | 1 / 0 | 20 |
| 1 | Cytosolic ribosomal proteins | 4 / 0 | 1 / 6 | 1 |
| 1 | Pyrimidine and dNTP synthesis | 4 / 0 | 3 / 0 | 10 |
| 1 | Respiratory complexes III/IV | 4 / 0 | 2 / 0 | 13 |
| 5 | G2/M phase | 3 / 0 | 2 / 1 | 10 |

Cytosolic ribosomal protein RNA ranked first in both screens, but the direction changed. Its four Wessels responses all exceeded expectation, while six of its seven Norman responses fell below. An above-addition response means the double had more marker RNA than the singles predicted, even if expression fell relative to control. Across all 32 programs, the two prevalence rankings had Spearman ρ = 0.416; ties are common because the counts are small. [All 32 ranked programs, with counts](../../stats/knock_check/knock_check_rankComparison.csv) · [All pair–program decisions](../../stats/knock_check/knock_check_pairProgramDecisions.csv.gz)

![Percentage of eligible pairs with a repeated departure above or below addition in both screens](../../stats/knock_check/knock_check_figuresNormanWesselsPrograms.png)

*Rows follow the Wessels rank. Blue and orange bars show the percentages of eligible pairs with repeated responses below and above addition. The denominators are 104 Norman pairs and 136 Wessels pairs. Tied programs have the same rank.*

**The most stable responses were concentrated in two double knockdowns.** Only four of the 109 Wessels nominees passed in at least eight of ten allocations. Ribosome-biogenesis RNA exceeded expectation under both MED16 + MED24 and MED22 + MED24. For MED22 + MED24, spliceosome RNA also exceeded expectation and lysosomal RNA fell below it. These observations identify pairs worth following up. Reallocating cells from one screen supplies technical repeat measurements.

## Why the Wessels network is empty

A link had to reproduce the Norman sign with |ρ| ≥ 0.35 across all four rule–readout combinations in both cell-half orientations. It had to pass at the reference allocation and in at least eight of ten allocations. **No link cleared the eight correlation checks in the Norman direction in even one Wessels allocation.** In the reference allocation, 12 links had the Norman sign throughout but fell below the magnitude threshold. The other 17 had inconsistent signs.

| Reference link | Weakest Norman ρ | Wessels ρ across eight checks | Interpretation |
|---|---:|---:|---|
| Glycolytic enzyme RNA and mitochondrial ribosome RNA | +0.612 | +0.118 to +0.339 | Norman’s strongest link stayed positive in Wessels. Every check was below 0.35. |
| Complexes III/IV and ATP synthase RNA | +0.460 | +0.157 to +0.432 | Closest Wessels link by its weakest correlation. Some individual checks cleared the threshold. |
| Lysosome and spliceosome RNA | −0.437 | −0.341 to +0.083 | Norman’s sole negative link had mixed directions in Wessels. |

![All eight Wessels reference-split correlations for each of the 29 Norman links](../../stats/knock_check/knock_check_figuresLinkEvidenceHeatmap.png)

*Heatmap values are oriented to the Norman sign. Positive values agree with Norman. Rows group each program with its tested partners, ordered within each group by the weakest aligned correlation. A/B and B/A specify the cell halves for the first and second programs in that row. The columns are grouped by RNA readout, then by additive rule. Outlines mark the 23 of 232 individual correlations that reached 0.35 in the Norman direction.* [All signed coefficients](../../stats/knock_check/knock_check_linkCorrelations.csv.gz) · [Vector heatmap](../../stats/knock_check/knock_check_figuresLinkEvidenceHeatmap.svg)

**Crossing guide orders gave the same network result.** Restricting ordinary cell splits to the 86 pairs with at least 30 cells in each guide order yielded 0/29. Comparing one entire guide order against the other yielded 0/29, including after exchanging which parent and control halves supplied each order. The median correlation of a program’s *own* log-additive departure across the two measurements was 0.162 for the ordinary 136-pair split, 0.200 for the ordinary 86-pair subset and 0.192 for the guide-order split (0.129 after the exchange). Weak repeatability of the departure measurements limits the ability to detect links. [Program repeatability by design](../../stats/knock_check/knock_check_programSelfCorrelations.csv)

On those same 86 pairs, 79 responses had been nominated under the pooled cutoffs. Of them, 31 passed in the ordinary split. Each guide-order assignment retained 23, and 12 specific responses passed both assignments. The guide-order check changes how the doubles are measured while preserving the same pair inventory and pooled nomination cutoffs. Because lineage, intervention and target selection all changed between screens, this comparison cannot isolate a cause for the differences or establish absence of regulation.

## What was compared

Norman measured gene activation in K562 leukemia cells. Wessels used Cas13d to knock down transcripts in THP-1 leukemia cells, including regulators of myeloid differentiation. Both screens had paired perturbations and matched single perturbations. The 104 Norman development pairs involve 70 parent genes. The 136 eligible Wessels pairs involve 24. Their parent target lists have zero genes in common. The comparison asks whether the same **RNA programs** depart from their own screen’s additive expectations, and whether the same programs move together across that screen’s pairs. [Wessels et al., Nature Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10030154/) · [Frozen comparison protocol](extra_notes_wesselsRankLinkProtocol.md)

Both screens use the same 32 frozen program definitions and 749 distinct human marker genes. For each pair the measured RNA response is compared to the expectation from its two separately measured parents. Two additive rules (log2 and linear CPM), each measured on two scales (average log2 marker shift and average marker CPM shift), give four versions of each departure. The rank counts large, same-direction departures that also clear all four cutoffs in **both** cell halves. A program has 104 opportunities in Norman and 136 in Wessels. Each screen estimates its own size cutoffs using the other four perturbation folds. [Program definitions](../../stats/panel_fixed/panel_fixed_markers.csv) · [Norman ranking](../model_plans/model_plans_normanProgramRepeatability.md)

## Reproduce the comparison

Open the notebook within a checkout and choose **Run All**. It reads the compact residual archives, recomputes the ranking and links, checks them against a second implementation, and renders the figures on CPU. The raw-count audit reconstructs the native marker measurements for the first alphabetical Wessels pair from the H5AD. Joung outcomes remained sealed. [Run All notebook](../../books/knock_score/knock_score_wesselsSharedPrograms.ipynb) · [Raw-count verification](../../codes/knock_check/knock_check_verifyPooledPair.py)
