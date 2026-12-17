# Ribosome-biogenesis RNA across Mediator knockdown pairs

**All eight Mediator pairs with sufficient cells in both guide orders showed a smaller pooled decline in ribosome-biogenesis RNA than log addition predicted. Only MED22 + MED24 cleared the size cutoff in every guide-order and reference-half comparison.** The endpoint measures RNA levels for 48 genes involved in nucleolar ribosome biogenesis in THP-1 cells. A direct measurement of new ribosome production would be needed to test whether production also changed. [All 15 pairs, counts and decisions](../../stats/media_pairs/media_pairs_pairComparison.csv) · [Earlier marker attribution](extra_notes_mediatorMarkerResults.md)

![Guide-order comparison of ribosome-biogenesis RNA departures in Wessels Mediator pairs](../../stats/media_pairs/media_pairs_figuresRibosomeByGuideOrder.png)

The panels show which target occupied the first guide position in the array. Each colored segment spans four estimates of observed minus expected RNA, each divided by its own cutoff. These estimates combine two additive rules with two RNA readouts. The **Above** column counts segments entirely to the right of +1. Colors indicate which half of the single-knockdown and control cells supplied the reference. Both colors use the same double-knockdown cells within a guide order. A dash marks insufficient cells for the order comparison. [Vector figure](../../stats/media_pairs/media_pairs_figuresRibosomeByGuideOrder.svg) · [Order-level data](../../stats/media_pairs/media_pairs_orderViews.csv)

## Where the evidence changes

Three pairs passed all four size cutoffs when pooling both guide orders. All three included MED24. The fourth evaluable MED24 pair, MED19 + MED24, missed the pooled cutoff and passed one of four order-by-reference comparisons.

| Pooled above-addition pair | Observed RNA shift | Expected from singles | Views passing | Mixed-cell splits passing |
|---|---:|---:|---:|---:|
| MED22 + MED24 | −0.586 | −1.283 | 4 / 4 | 8 / 10 |
| MED16 + MED24 | −0.443 | −0.931 | 3 / 4 | 8 / 10 |
| MED14 + MED24 | −0.479 | −0.926 | 2 / 4 | 0 / 10 |

Observed and expected shifts are in log2 RNA units relative to lane-matched controls. Each row uses the same 48 markers. The expected column adds the single-knockdown log2 shifts. The ten mixed-cell checks split both guides together in different ways. They can agree even if one guide order alone gives a weaker response.

- **MED22 + MED24** had 120 cells per guide order. Even its weakest measurement reached 1.28 times the cutoff. The observed decline was 0.70 log2 units smaller than expected.
- **MED16 + MED24** had 162 cells with MED16 first and 50 with MED24 first. With MED24 first, changing the reference half moved the weakest measurement from 1.18 times the cutoff to 0.26. Both estimates remained above addition.
- **MED14 + MED24** barely cleared the pooled boundary (1.00064 times the cutoff). Both reference halves passed with MED14 first and neither passed with MED24 first. The per-order cell counts were similar (64 and 55).

Among the eight evaluable pairs, six stayed above addition under every combination of measurement, guide order and reference half. None consistently cleared the below-addition cutoff. The shared direction points to a broader pattern worth testing. The strongest evidence for a *large* departure in both guide orders belongs to MED22 + MED24. The size cutoffs are descriptive. Differences between pairs and their underlying mechanisms would need independent validation. [Frozen comparison rule](extra_notes_mediatorPairDesign.md) · [Wessels study](https://www.nature.com/articles/s41592-022-01705-x)

## Which pairs could we assess?

The screen included six Mediator targets and all 15 pairings. Five pairings involved MED13L, whose single knockdown had 27 cells, below the 30-cell minimum needed to estimate its contribution to addition. All ten remaining pairs qualified for pooled scoring. Two had fewer than 30 double cells in one order, MED14 + MED16 (29 and 30) and MED16 + MED19 (136 and 3). Those seven unresolved pairs limit any claim of specificity. MED13L was included as a member of the Mediator kinase module. [Cell counts](../../stats/media_pairs/media_pairs_pairComparison.csv) · [Structural study of human Mediator](https://pmc.ncbi.nlm.nih.gov/articles/PMC11832219/)

The [CPU Run All notebook](../../books/media_pairs/media_pairs_wesselsMediatorPairs.ipynb) rebuilds the comparison from archived Wessels measurements. Joung remained sealed.

The [MED24 outside-partner comparison](extra_notes_med24PartnerResults.md) applies the same rules to all 16 assayed partners outside Mediator.
