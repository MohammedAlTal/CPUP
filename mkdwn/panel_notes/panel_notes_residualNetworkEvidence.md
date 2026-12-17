# Biological review of the residual networks

**The four recurring links have plausible biological context. No paper reviewed here validates the exact correlation between our two RNA residuals.** The targeted review followed initial data inspection. The literature supplied no model inputs.

## Why these markers?

We matched the same 177 genes across K562 and THP-1, using disjoint lists. The [coverage audit](../../stats/resid_links/resid_links_coverage.csv) includes every supplied manual panel in either screen and the reason for exclusion. The [marker list](../../stats/resid_links/resid_links_markers.csv) also gives each background gene's permutation stratum. The original G1/S markers were unavailable in both ranked archives. Original erythroid and MHC-I markers were too sparse in Norman. We retained the full v1 definitions for a [separate development analysis](../../stats/resid_links/resid_links_figuresOriginal.png).

| RNA readout | Markers | Interpretation limit |
|---|---:|---|
| Glycolysis | 6 | Enzyme transcripts cannot establish glycolytic flux or a specific PKM isoform. |
| Cytosolic ribosomal proteins | 75 | These are mRNAs encoding proteins. They do not quantify rRNA or the rate of protein synthesis. |
| Translation factors | 20 | Initiation and elongation components can change differently from translation efficiency. |
| Respiratory complex I | 24 | Nuclear transcripts for subunits. We excluded NDUFA4 following [its reassignment to complex IV](https://pubmed.ncbi.nlm.nih.gov/22902835/). |
| Respiratory complexes III and IV | 18 | The matched list contains no complex V marker. We narrowed the source label accordingly. |
| Proteasome | 13 | This list includes regulatory subunits and core subunits. It cannot quantify proteolytic activity. |
| Spliceosome | 14 | Component abundance cannot identify alternative splice forms or spliceosome assembly. |
| Chaperones | 7 | Includes cytosolic and mitochondrial proteins. This is a mixed readout with no direct assay of HSF1 activity. |

The MYC proxy was excluded because it reused LDHA and HSPD1. Sharing a marker can create correlations mechanically. Disjoint genes still share cell composition, normalization and measurement noise.

## How much does the literature support?

The **gold outlines** identify the two connections with evidence for physical assembly involving the represented systems. Gold does not certify the computed link. The use of K562 activation and THP-1 knockdown makes a common mechanistic interpretation especially uncertain.

| Link | What independent research supports | What is missing here |
|---|---|---|
| Spliceosome / chaperones | [Malinová et al.](https://pubmed.ncbi.nlm.nih.gov/28515276/) showed a role for HSP90/R2TP in the assembly of the U5 component PRPF8. | PRPF8 is outside the retained splicing list. All three Wessels chaperone positives were HSP90AB1. The technical cross-readout correlations were only 0.094 and 0.215. |
| Respiratory I / III and IV | [Human respiratory chain structures](https://www.nature.com/articles/s41467-025-68274-3) show physical assembly of complexes I, III and IV. | RNA abundance cannot measure assembly. Wessels had one labeled event for I and zero for III/IV. |
| Glycolysis / chaperones | A [hepatocellular carcinoma study](https://pubmed.ncbi.nlm.nih.gov/29262861/) found HSP90 binding to PKM2 and altered PKM2 abundance. | Our RNA readout does not resolve PKM2. Different tissue and protein-level evidence cannot predict these RNA signs. No Wessels glycolytic marker crossed both thresholds. |
| Proteasome / spliceosome | A [human endothelial-cell study](https://pubmed.ncbi.nlm.nih.gov/22702956/) linked proteasome inhibition to changes in splicing factors and alternative RNA processing. | This is a different intervention and cell type. The crossed Wessels correlations here were −0.131 and +0.010. |

## A useful counterexample

Ribosomal proteins and translation factors are biologically related. [Thoreen et al.](https://pubmed.ncbi.nlm.nih.gov/22552098/) studied the sensitivity of translation of growth-related mRNAs to mTORC1 inhibition. Our *measured* residual correlations for this link were 0.628 in Norman, 0.622 in Wessels array 1 and 0.599 in array 2. The partner model's correlations were only 0.196 and 0.259. The missing line in the display reflects a failure of forecast agreement. It cannot be used to argue that the two systems are unrelated.

[Main analysis](../score_notes/score_notes_residualNetworks.md) · [Full table](../../stats/resid_links/resid_links_edges.csv) · [Earlier K562 review](panel_notes_networkLiterature.md) · [Earlier THP-1 review](panel_notes_wesselsLiterature.md)
