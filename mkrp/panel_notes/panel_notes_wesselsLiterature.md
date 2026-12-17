# Which THP-1 relationships have independent support?

The clearest biological parallel is the **inverse association between G1/S and phagocyte RNA**. Across 136 double knockdowns, their Spearman correlation was −0.541. In a separate THP-1 differentiation experiment, fewer cells entered S phase, E2F1 expression declined and macrophage markers rose. The gold outline in the figure indicates this shared direction. The stimulus, endpoints and sampling design differed. None of the six exact program correlations has independent validation in the papers reviewed here. [Gažová et al., 2020](https://doi.org/10.3389/fcell.2020.00498)

## Six measured associations

Each value compares the rankings of 136 double-knockdown conditions by two RNA shifts. The marker sets are disjoint. Each shift still depends on a common RNA denominator and shared lane references. Replication, glycolytic enzyme, phagocyte and ribosomal protein transcripts are proxies. They do not directly measure cell division, glucose flux, particle ingestion or protein synthesis. [Frozen genes](../../stats/knock_fixed/knock_fixed_panels.json) · [Measured correlations](../../stats/knock_score/knock_score_relationships.csv)

| Program pair | ρ | Range after omitting one parent | Evidence and limits |
|---|---:|---:|---|
| G1/S and phagocyte | −0.541 | −0.691 to −0.461 | The separate [THP-1 time course](https://doi.org/10.3389/fcell.2020.00498) supports the inverse pattern during differentiation. This is the highlighted association. |
| G1/S and glycolysis | +0.537 | +0.465 to +0.622 | In a [mouse leukemia model](https://www.nature.com/articles/cddiscovery20158), a proliferative advantage under metabolic stress depended on glycolysis. The species and assay differ. |
| Phagocyte and ribosomal | −0.399 | −0.509 to −0.242 | [THP-1 differentiation experiments](https://doi.org/10.3390/jcdd13090450) found selective changes in RPS15A while RPL13A and RPL17 were largely preserved. Individual proteins cannot establish a uniform response across the 76 RNA markers. |
| G1/S and ribosomal | +0.222 | −0.017 to +0.416 | The sign changes without MED24. A [THP-1 study of ribosomal RNA transcription](https://doi.org/10.1371/journal.pone.0098586) addresses growth arrest and differentiation. Our panel measures messenger RNAs encoding ribosomal proteins, a different quantity. |
| Glycolysis and ribosomal | +0.034 | −0.139 to +0.201 | [Oda et al.](https://pubmed.ncbi.nlm.nih.gov/16481368/) measured HIF-1 activity and ribosomal protein S6 phosphorylation during differentiation. This does not predict coordinated transcript changes across knockdowns. |
| Glycolysis and phagocyte | +0.026 | −0.081 to +0.131 | [Oda et al.](https://doi.org/10.1152/ajpcell.00614.2005) studied metabolic responses to differentiation. [Functional phagocytosis measurements](https://pubmed.ncbi.nlm.nih.gov/29625541/) vary with time and substrate. Neither predicts a single RNA correlation across this screen. |

The ranges are a descriptive sensitivity check. Starting with the [observed shifts](../../stats/knock_score/knock_score_ensemble.csv), remove every pair containing one of the 24 parents, rerank the remaining pairs and recompute the six correlations. Report the minimum and maximum across those 24 deletions. These are neither confidence intervals nor new prediction fits. Three associations retain their sign across every deletion.

## What Wessels validated for HDAC3 + KDM1A

[Wessels et al., Fig. 4c–d](https://pmc.ncbi.nlm.nih.gov/articles/PMC10030154/) reported an enhanced response to the double knockdown and confirmed increased CD11b and CD14 with a separate CRISPR interference experiment and flow cytometry. The published numbers below come from the CD11b surface-protein screen. The RNA rows reuse the underlying study and apply our own scoring rule. The 15-gene phagocyte list excludes both ITGAM (CD11b) and CD14.

| Measurement | HDAC3 | KDM1A | Both |
|---|---:|---:|---:|
| Published CD11b surface protein, log₂ fold change | +0.53 | +2.41 | +2.85 |
| Phagocyte RNA, mean log₂ shift | +0.369 | +0.788 | +0.914 |
| G1/S RNA, mean log₂ shift | +0.111 | +0.167 | −0.807 |

The double had 99 cells. Its phagocyte score exceeded either single and fell 0.243 below their sum of 1.157. Its G1/S shift went in the opposite direction to the two single shifts. The authors' synergy description concerns their protein assay and comparison. Exceeding the larger single response is a different criterion from exceeding the sum of two log shifts. We use this example to illustrate that distinction. It cannot establish synergy on our RNA scale or a causal link between the programs.

[Study design](../model_notes/model_notes_wesselsProtocol.md) · [Count reconciliation](../assay_notes/assay_notes_wesselsCounts.md) · [Figure code](../../codes/knock_score/knock_score_plotWesselsEvidence.py)
