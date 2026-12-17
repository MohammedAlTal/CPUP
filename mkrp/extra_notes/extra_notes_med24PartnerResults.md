# Ribosome-biogenesis RNA when MED24 is paired outside Mediator

**All 15 scorable double knockdowns showed a smaller decline in ribosome-biogenesis RNA than log addition predicted. None of the 11 pairs with sufficient cells in both guide orders cleared the size cutoff in every comparison.** All partner names, physical guide arrays, cell counts and exclusions are in the [16-partner table](../../stats/med24_group/med24_group_pairComparison.csv).

![Ribosome-biogenesis RNA for MED24 paired with each outside target, aligned by which guide was first](../../stats/med24_group/med24_group_figuresRibosomeByMed24Order.png)

For each physical order, A and B use different cells as the single-knockdown and control references. Each plotted score is the smallest of four signed departure-to-cutoff ratios across the two additive rules and two RNA readouts. A score above 1 means that all four measurements cleared their own cutoff. The MED22 row reproduces the earlier within-Mediator reference and is excluded from the outside-partner counts. [Vector plot](../../stats/med24_group/med24_group_figuresRibosomeByMed24Order.svg) · [Values by order and reference half](../../stats/med24_group/med24_group_orderViews.csv)

## The three pooled hits

| MED24 partner | Pooled RNA shift | Expected from singles | Cells with MED24 first / partner first | MED24 first | Partner first |
|---|---:|---:|---:|---|---|
| SSRP1 | −0.579 | −1.028 | 40 / 106 | 2 of 2 pass | 0 of 2 pass |
| GFI1 | −0.516 | −0.910 | 0 / 148 | Insufficient for reciprocal test | — |
| RCOR1 | −0.459 | −0.913 | 25 / 122 | Insufficient for reciprocal test | — |

Pooled shifts are changes in the 48-marker RNA score relative to controls, in log2 units. The expected column adds the single-knockdown shifts. With SSRP1, RNA fell **0.449 log2 units less than expected**. The weakest ratio was 1.36 or 1.69 with MED24 first, depending on the reference half. With SSRP1 first, the corresponding values were 0.57 and 0.94. In the separate check that mixed both guide orders before splitting cells, SSRP1 passed in one of ten partitions. GFI1 and RCOR1 passed in none. [Pooled measurements](../../stats/med24_group/med24_group_pooledViews.csv) · [Mixed-cell checks](../../stats/med24_group/med24_group_mixedHalfViews.csv)

**EP300 and FLI1 also passed two of four guide-order checks.** EP300 passed with either order using reference A, then missed with both using reference B. FLI1 passed with FLI1 first using either reference half, and missed twice with MED24 first. Neither cleared the original pooled cutoff. The other eight order-testable outside partners passed zero of four. No outside pair met the symmetric below-addition criterion.

## What the result supports

Across the 11 order-testable partners, eight stayed above addition on all 16 measurements even without pooling. The shared direction therefore extends beyond the Mediator complex. The large response that survives all size checks remains distinctive for **MED22 + MED24** in this screen. Four within-Mediator partners and 11 outside partners of MED24 qualified for the full comparison. Only MED22 passed. Every pair uses the same MED24 single-knockdown arm, so these counts are descriptive. The experiment measures RNA abundance for 48 markers. Establishing a change in the rate of ribosome production would require a direct assay. [Within-Mediator comparison](extra_notes_mediatorPairResults.md) · [Wessels source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10030154/)

Five outside partners lack a reciprocal result. GFI1, HDAC3, IKZF1 and RCOR1 had 0, 17, 29 and 25 cells with MED24 first, respectively. MYB had only 15 single-knockdown cells, so its additive expectation was ineligible even though both double orders had enough cells. No magnitude decision is assigned to an untested order comparison. [Eligibility and thresholds](extra_notes_med24PartnerDesign.md)

The [CPU Run All notebook](../../books/media_pairs/media_pairs_wesselsMed24Partners.ipynb) rebuilds the table and plot from the Wessels archive and independently checks all 44 order-by-reference values. A separate reconstruction from 4,909 raw Wessels cells reproduced all 236 underlying pooled and guide-order residuals to numerical precision (largest absolute difference below 8 × 10⁻¹⁵ standardized units). Joung remained sealed. [Progress against the expansion plan](../README.md)
