# Biological review and freeze of the shared manual panels

**Use 32 primary RNA readouts in the Norman development ablation.** Seven broader signatures are available for sensitivity analysis. The starting catalogue had 39 programs. Splitting respiratory complexes III/IV from ATP synthase created one extra readout. TGF-β/SMAD fell below the marker minimum. All 39 scored readouts together cover 808 distinct human genes. The primary panel alone covers 749. [Frozen endpoint table](../../stats/panel_fixed/panel_fixed_endpoints.csv) · [Marker IDs, screen-specific symbols and weights](../../stats/panel_fixed/panel_fixed_markers.csv)

## How the panel was chosen

We reviewed the **19 flagged programs that passed** the earlier measurement gate. Twelve of the original 19 retain a specific primary interpretation and seven move to sensitivity. The 19 previously routine programs carry forward under their existing RNA-level interpretations. The remaining source program, TGF-β/SMAD, had already failed measurement eligibility. [Previous review of the 39 source programs](../../stats/panel_shift/panel_shift_reviewTable.csv) · [Decisions for each source program and the added endpoint](../../input/panel_fixed/panel_fixed_biologicalDecisions.csv)

For each retained marker we required a unique symbol and matching, unique endogenous Ensembl ID in both expression matrices. Any feature identified as a perturbation target in either screen was ineligible. In each screen's designated reference-control pool we required at least 5% of cells with detectable RNA and at least 1 pooled count per million endogenous RNA counts. We reapplied these criteria to the original eligible features and all 18 proposed aliases. Only S-control expression rows were read during this freeze, comprising 2,425 Norman cells and 142 Wessels cells. No double-perturbation outcomes informed the decisions. [Control and feature checks](../../codes/panel_shift/panel_shift_freezeControlEvidence.py) · [Earlier audit of all candidate genes](../../stats/panel_shift/panel_shift_controlGeneQc.csv)

Each scored program contains at least four markers. Its value is the equal-weight mean of marker RNA log₂ fold changes against the assigned lane-matched control. An increase means that, on average, the marker transcripts became more abundant relative to the RNA library. Changes in total RNA per cell, protein activation, metabolite concentrations and the fraction of cells in a particular state require other measurements. Primary status indicates a sufficiently interpretable transcript readout for the pooled comparison. It makes no claim about predictability or experimental replication in another cell line. [Frozen implementation and thresholds](../../codes/panel_shift/panel_shift_freezeSharedPanels.py)

## Decisions on all 19 flagged, measurable source programs

A count below gives the final scored markers. An exploratory row can still be biologically interesting. For instance, the apoptosis regulator score collects transcripts that can push death signaling in opposite directions.

| Source program | Use and markers | Biological decision and evidence |
|---|---|---|
| AP-1 / immediate early | Sensitivity · 5 | FOSL1, JUNB and JUND supply three AP-1 subunits. IER2 and KLF6 broaden this into an early-response RNA readout. Stimulus and timing matter. [Tullai et al.](https://pubmed.ncbi.nlm.nih.gov/17575275/) |
| Apoptosis regulators | Sensitivity · 13 | CASP8 and PMAIP1 can promote death signaling, whereas BIRC2 and CFLAR can restrict it. The unsigned mean has no unique direction for cell death. [Reactome intrinsic apoptosis](https://reactome.org/content/detail/R-HSA-109606) |
| G2/M | Primary · 48 | All 47 exact-symbol markers match the Seurat 2019 G2/M list. HN1/JPT1 restores a 48th. A change can reflect the proportion of mitotic cells. [Seurat reference genes](https://satijalab.org/seurat/reference/cc.genes.updated.2019) |
| S phase | Primary · 40 | BRIP1, MCM2 and RPA2 are plausible replication-associated genes outside the cited Seurat 2019 S list. Removing them restores a traceable reference subset. [Seurat reference genes](https://satijalab.org/seurat/reference/cc.genes.updated.2019) |
| Cholesterol biosynthesis | Primary · 14 | Retain MVD, a mevalonate-pathway enzyme. Remove LDLR, INSIG1 and SREBF2 to isolate biosynthetic enzyme expression from uptake and regulation. [Reactome cholesterol biosynthesis](https://reactome.org/content/detail/R-HSA-191273) |
| G1/S replication | Primary · 4 | Preserve the original E2F1, MCM2, MCM7 and PCNA anchor. Four markers give a narrow readout of replication-associated RNA and phase composition. [Reactome G1/S transcription](https://reactome.org/content/detail/R-HSA-69205) |
| Basal transcription machinery | Primary · 33 | Retain RNA polymerase II and associated general factors, including CDK7 in TFIIH. Remove multifunctional GTF2I. Library-normalized counts cannot establish absolute transcription rate. [Reactome Pol II pre-transcription events](https://reactome.org/content/detail/R-HSA-674695) |
| Heat shock / HSF1 | Sensitivity · 12 | HSPA1A/B, constitutive HSPA8 and mitochondrial HSPD1/HSPE1 report different chaperone systems. Their average gives limited specificity for heat or HSF1. [Mendillo et al.](https://pubmed.ncbi.nlm.nih.gov/22863008/) |
| Hypoxia / HIF1 | Sensitivity · 10 | The signature combines BNIP3/BNIP3L with glycolytic genes. Four genes also belong to the glycolysis panel. Neither oxygen tension nor HIF binding was assayed here. [Schödel et al.](https://pubmed.ncbi.nlm.nih.gov/21447827/) |
| Iron and heme | Sensitivity · 14 | FTH1/FTL, SLC11A2 and FECH participate in storage, transport and heme production, respectively. They have no common sign for changes in available iron. [Reactome iron transport](https://reactome.org/content/detail/R-HSA-917937) |
| Lysosome / V-ATPase | Primary · 28 | ATP6V0B, NPC2 and TPP1 represent proton-pump machinery, sterol handling and degradation. Use a broad lysosomal machinery label. A pH or cargo assay would test function. [Sardiello et al.](https://pubmed.ncbi.nlm.nih.gov/19556463/) |
| Replication licensing | Primary · 14 | Keep ORC1–6, MCM2–7, CDC6 and CDT1. Remove CDC7 and DBF4 because their kinase acts in origin firing, downstream of licensing. [Reactome pre-replicative complex](https://reactome.org/content/detail/R-HSA-68867) |
| MYC-associated growth | Sensitivity · 13 | These growth and metabolic transcripts respond to multiple inputs. MYC can amplify already active transcription in a context-dependent way. [Lin et al.](https://pubmed.ncbi.nlm.nih.gov/23021215/) |
| NF-κB response | Sensitivity · 4 | NFKBIA and NFKBIE encode feedback inhibitors. Alongside NFKB1 and TNFAIP2 they give a small feedback-associated RNA signature whose sign depends on response timing. [Hoffmann et al.](https://pubmed.ncbi.nlm.nih.gov/12424381/) |
| NRF2 / redox | Primary · 6 | Retain GCLC, GCLM, GSR, NQO1, SLC7A11 and TXNRD1. Removing seven broad transport, iron and central-metabolic markers yields a redox-defense readout. Direct assignment to NRF2 requires independent evidence. [Mitsuishi et al.](https://pubmed.ncbi.nlm.nih.gov/22789539/) |
| Respiratory complexes III/IV/V | Primary · 19 and 15 | Preserve the 19 nuclear complex III/IV markers. Give the 15 recovered nuclear complex V subunits their own ATP synthase score. [Human MitoCarta3.0](https://www.broadinstitute.org/files/shared/metabolism/mitocarta/human.mitocarta3.0.html) |
| Pentose phosphate / NADPH | Primary · 6 | Remove IDH1 and ME1, which can supply NADPH through other reactions. G6PD, PGD, RPE, RPIA, TALDO1 and TKT cover both branches of the pathway. [Reactome pentose phosphate pathway](https://reactome.org/content/detail/R-HSA-71336) |
| TCA cycle | Primary · 18 | Remove PDHA1/PDHB, which help supply acetyl-CoA upstream of the cycle. Retain IDH2 and SDHC as cycle-associated machinery. Reaction direction and flux remain unmeasured. [Human MitoCarta3.0](https://www.broadinstitute.org/files/shared/metabolism/mitocarta/human.mitocarta3.0.html) |
| Translation initiation / elongation | Primary · 28 | EEF1A1 contributes aminoacyl-tRNA delivery. The score reports expression of cytosolic translation factors. Protein synthesis rate requires an independent assay. [Reactome translation elongation](https://reactome.org/content/detail/R-HSA-156842) |

## Why ATP synthase reappeared

Norman used older names such as **ATP5A1**, while Wessels used **ATP5F1A** for the same locus, **ENSG00000152234**. These features were detected in 96.8% and 95.1% of the respective controls. All 15 complex V aliases match one-to-one by Ensembl ID, HGNC previous and approved symbols, and the MitoCarta complex V subunit annotation. Across these 15 genes, detection ranged from 83.9% to 100% in Norman and 88.7% to 100% in Wessels. The separate score describes nuclear-encoded ATP synthase subunit RNA. Mitochondrial-encoded subunits, enzyme assembly and ATP production remain outside its scope. [All pairs with IDs, detection and CPM](../../stats/panel_fixed/panel_fixed_aliasAudit.csv) · [HGNC approved gene records](https://www.genenames.org/download/statistics-and-files/) · [Human MitoCarta3.0](https://www.broadinstitute.org/files/shared/metabolism/mitocarta/human.mitocarta3.0.html)

![Control detection for all 15 complex V aliases](../../stats/panel_fixed/panel_fixed_complexVControls.png)

Two of the three non-respiratory aliases passed. HN1/JPT1 rejoins G2/M, and CASC5/KNL1 rejoins the kinetochore panel. C10orf2/TWNK is a confirmed identity match, but only 6 of 142 Wessels S cells expressed it (4.23%). It stays out of the mitochondrial biogenesis panel. Separately, SMAD6 reached 7 of 142 Wessels controls (4.93%). This leaves only ID1, JUNB and SKIL for the TGF-β/SMAD program. That program receives no weights or predictions. [Alias audit](../../stats/panel_fixed/panel_fixed_aliasAudit.csv) · [Original control measurements](../../stats/panel_shift/panel_shift_controlGeneQc.csv)

## What remains uncertain

The old single-target split halves give context for the seven sensitivity readouts. Under the unchanged AP-1 and NF-κB definitions, the median Wessels rank correlations were −0.21 and −0.06 across the ten cell splits. The analogous Norman values were 0.53 and 0.62. This shows unstable ranking of Wessels single targets for these two particular signatures. The same cells contributed to repeated splits, and each screen has a different perturbation design. Values for the previous marker definitions cannot be assigned to the revised primary sets. [Previous split-half measurements](../../stats/panel_shift/panel_shift_reviewTable.csv)

For future network work, correlated readouts may share the very RNA measurements used to score them. G1/S and licensing share MCM2 and MCM7. Hypoxia and glycolysis share ALDOA, ENO1, LDHA and PGK1. Prespecify a shared-marker removal analysis before interpreting an edge between these programs. Even a reproducible association between disjoint scores needs intervention or independent functional evidence to establish mechanism. [Frozen marker memberships](../../stats/panel_fixed/panel_fixed_markers.csv)

## Reproducing the freeze

From the repository root, with the two local raw H5ADs and the original Wessels GEO archive available, run the following. The Wessels archive supplies its human feature annotations.

```bash
PYTHONPATH=src python -m cdse_panel.shared_programs.freeze_shared_panels \
  --wessels-archive /path/to/GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz \
  --output-dir /tmp/shared-panel-freeze
```

Compare the output hashes with the released manifest. Its SHA-256 at the pre-fit freeze was `9e1b315d1b73e1f11b348a94adb8dd320ea053b45679f69157510871ed67e3e7`. Published sources support interpretation and nomenclature. Eligibility uses the actual assays' feature axes and reference RNA. [Manifest](../../stats/panel_fixed/panel_fixed_manifest.json) · [HGNC evidence excerpt](../../input/panel_fixed/panel_fixed_aliasEvidence.csv)

| External source checked | What we compared | SHA-256 of consulted file |
|---|---|---|
| [HGNC complete TSV](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt) | For each of the 18 candidate IDs, the approved symbol, previous symbol and gene-group annotations | `40c6b8be5076a51627fad2ce94a7d3b454d02eeae29a235548b1d73834bca4ea` |
| [Seurat 2019 lists, pinned file](https://github.com/satijalab/seurat/blob/d28233a843ede385acdee1cae7e9fb9d70e76078/data/cc.genes.updated.2019.rda) | Literal marker membership in its human S and G2/M sets, with JPT1 reconciled by ID | `ffd7a3644f3137098d0d4b35c5ff654d70377a3ceab597b8159b0b9d16d84edf` |
| [Broad Human MitoCarta3.0](https://www.broadinstitute.org/files/shared/metabolism/mitocarta/human.mitocarta3.0.html) | All 15 previous symbols and current symbols in rows classified as complex V subunits | `802f5e6a1d9fcb18c7c5fc260a1465a55ee82238fd9a19397b1b04822e3b94ff` |
