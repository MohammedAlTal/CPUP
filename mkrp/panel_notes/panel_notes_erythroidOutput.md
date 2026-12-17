# Choosing an erythroid-output panel

The signed-off endpoint measures K562 RNA associated with heme and iron handling and the red-cell membrane. Norman et al. already reported erythroid responses in this screen. SHERLOCK uses lineage marker sets to interpret decoded factors and to measure single-perturbation responses. These studies motivate the endpoint. The project's research question concerns prediction of a held-out pair's response when its single activations are known. [Norman et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6746554/) · [SHERLOCK factor markers](https://www.biorxiv.org/content/10.64898/2026.09.25.754573v1.full#sec-43) · [SHERLOCK perturbation scores](https://www.biorxiv.org/content/10.64898/2026.09.25.754573v1.full#sec-44) · [Research question](../study_notes/study_notes_researchQuestion.md)

Five candidates were specified for this control-only check before their counts were inspected. They form a project-specific selection from genes included across the two SHERLOCK lists. The rule required a unique measured feature, no direct screen target, at least 1 pooled CPM, and a positive count in at least 5% of S controls. At least four genes had to pass, with at least one from each functional group. Lane summaries were a diagnostic. They did not determine eligibility. [Machine-readable definition](../../input/panel_k562s/panel_k562s_panels.json)

| Gene | Reason for candidacy | Controls detected / 2,425 | Detected | Pooled CPM | Lanes meeting both cutoffs / 8 | Decision |
|---|---|---:|---:|---:|---:|---|
| ALAS2 | Erythroid heme synthesis | 548 | 22.60% | 20.91 | 8 | Include |
| AHSP | α-globin chaperone | 24 | 0.99% | 0.72 | 0 | Omit |
| GYPA | Red-cell membrane glycoprotein | 2,258 | 93.11% | 243.38 | 8 | Include |
| SLC25A37 | Mitochondrial iron transport | 1,954 | 80.58% | 128.51 | 8 | Include |
| ANK1 | Membrane skeleton | 1,028 | 42.39% | 39.54 | 8 | Include |

All five mapped uniquely and cleared the direct-target exclusion. Four passed the pooled expression criteria, with two genes in each functional group. AHSP failed both pooled thresholds. The denominator for CPM was 37,451,405 whole-transcriptome UMIs across the S controls. A technical lane measures consistency within this experiment. Independent cultures would be needed to evaluate biological reproducibility. [Control evidence](../../input/panel_k562s/panel_k562s_sControlEvidence.csv)

The four genes represent several erythroid-associated functions. An RNA shift alone cannot identify a maturation stage, and gene-level ANK1 counts combine transcripts with different promoter usage. Equal weighting of per-gene log changes gives GYPA and ALAS2 the same coefficient despite their different baseline abundances. Inspect marker-level agreement and the effect of dropping one gene before interpreting a large mean shift. [Stage-resolved human erythroid RNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC4041167/) · [ANK1 promoter usage](https://pmc.ncbi.nlm.nih.gov/articles/PMC3482866/) · [Biological review](panel_notes_biologicalReview.md) · [Draft map](../README.md)
