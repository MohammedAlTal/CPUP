# Which shared manual programs can we measure in both screens?

**38 of 39 programs pass the common RNA measurement rule.** The TGF-β/SMAD definition falls below the four-marker minimum. Among the 38 measurable definitions, 19 have priority curation items and 19 have routine review items. The table uses exactly the same retained genes and weights for K562 activation and THP-1 knockdown. Five program domains cover cell cycle, metabolism and organelles, RNA and protein synthesis, stress and proteostasis, and transcriptional responses.

[Full panel decisions, marker lists and biological interpretation](../../stats/panel_specs/panel_specs_panelReview.csv) · [Individual gene membership and exclusions](../../stats/panel_specs/panel_specs_geneMembership.csv) · [Control measurements](../../stats/panel_shift/panel_shift_controlGeneQc.csv) · [Norman score matrix](../../stats/panel_shift/panel_shift_normanSingleScores.csv) · [Wessels score matrix](../../stats/panel_shift/panel_shift_wesselsSingleScores.csv) · [Run All notebook](../../books/panel_specs/panel_specs_sharedManualPrograms.ipynb)

![All 39 shared program definitions with marker counts and review status](../../stats/panel_specs/panel_specs_markerReview.png)

## How eligibility was determined

1. Read only source memberships and annotations from the two manual dictionaries. The 39 shared names started with 21 identical lists. Retain the exact gene-symbol intersection for each name and assign equal, positive weights. A higher score means that the included marker transcripts rose on average. The raw dictionary and both source lists are preserved in the [alignment table](../../stats/panel_specs/panel_specs_definitions.csv).
2. Require an unambiguous endogenous feature, ≥1 whole-library CPM and detection in ≥5% of **each screen's pooled single-response control cells**. Norman supplied 2,425 frozen S controls and Wessels supplied 142. Exclude genes directly targeted in either screen. The raw duplicate identifiers and lane minima are available in the control table. Lane minima describe sensitivity and do not gate membership. Source candidates had already been filtered upstream, which limits the genes we can recover in this version.
3. Require at least four jointly eligible markers per program. The 808 unique candidate symbols yielded 803 eligible symbols across all 39 lists. The 38 scorable programs use 801 unique genes. Four unique symbols failed Wessels detection: CTPS2 (6/142), MCOLN1 (7/142), PPARGC1B (5/142), and SMAD6 (7/142). SOD2 mapped to two Wessels Ensembl IDs. All other retained symbols matched the same Ensembl ID in both screens. No exact-intersection symbol required removal for direct targeting in this release.
4. Record curation priority independently. Reasons include a mixed biological interpretation, a source-flagged retained gene, four or fewer retained genes, or either stage retaining <70% of its input markers. The 70% threshold triggers review only. Registry flags that used double outcomes play no role in eligibility. Fourteen definitions retain at least one upstream individual-gene warning. These warnings direct human curation. Selecting program endpoints from response-derived flags would make a later comparison exploratory. Read the [biological annotation dictionary](../../input/panel_specs/panel_specs_interpretations.csv) before deciding whether any particular score should become a primary endpoint.
5. Compute single-target repeatability after fixing membership. The table shows the median Spearman correlation of target rankings across ten splits of cells within each screen. The sampled targets differ across screens, and split halves from one experiment are technical replicates. Review these values alongside the [ten-split ranges and marker omissions](../../stats/panel_shift/panel_shift_technicalReview.csv). No minimum correlation was used for the marker-coverage pass.

## Review each program

“Source N/W” gives the number of supplied Norman and Wessels markers. “Kept/shared” gives the number surviving common measurement QC out of the exact overlap. An empty score for TGF-β/SMAD indicates insufficient coverage. In the review column, “flagged” means a retained gene carried an upstream caution, and “mapping” means the overlap is <70% of the larger source list. A routine decision still needs biological review before use as an endpoint.

| RNA readout | Source N/W | Kept/shared | Split-half ρ Norman | Split-half ρ Wessels | Decision or review item |
|---|---:|---:|---:|---:|---|
| Condensin and cohesin transcripts | 16/16 | 16/16 | 0.66 | 0.37 | Pass · routine |
| DNA repair pathway transcripts | 29/29 | 29/29 | 0.69 | 0.48 | Pass · routine |
| DNA replication machinery transcripts | 25/25 | 25/25 | 0.79 | 0.51 | Pass · routine |
| G1/S replication marker transcripts | 4/4 | 4/4 | 0.59 | 0.56 | Pass · ≤4 markers |
| G2 and mitotic transcripts | 49/53 | 47/47 | 0.55 | 0.41 | Pass · interpretation |
| Kinetochore and checkpoint transcripts | 27/28 | 25/25 | 0.73 | 0.48 | Pass · routine |
| Origin licensing transcripts | 16/16 | 16/16 | 0.72 | 0.46 | Pass · flagged |
| S phase transcripts | 43/43 | 43/43 | 0.76 | 0.60 | Pass · interpretation |
| Cholesterol synthesis transcripts | 17/17 | 17/17 | 0.74 | 0.34 | Pass · flagged |
| Complex I subunit transcripts | 37/37 | 37/37 | 0.92 | 0.19 | Pass · routine |
| Glycolytic enzyme transcripts | 9/9 | 9/9 | 0.93 | 0.33 | Pass · routine |
| Iron and heme handling transcripts | 14/14 | 14/14 | 0.89 | 0.15 | Pass · interpretation, flagged |
| Lipid synthesis transcripts | 11/10 | 10/10 | 0.67 | 0.52 | Pass · routine |
| Lysosome and acidification machinery transcripts | 29/30 | 28/29 | 0.86 | 0.66 | Pass · flagged. Excluded MCOLN1 |
| Mitochondrial biogenesis transcripts | 13/13 | 11/12 | 0.49 | 0.23 | Pass · routine. Excluded PPARGC1B |
| Pentose phosphate and NADPH enzyme transcripts | 9/9 | 8/8 | 0.52 | 0.11 | Pass · interpretation |
| Purine synthesis transcripts | 12/12 | 12/12 | 0.79 | 0.54 | Pass · routine |
| Pyrimidine and dNTP synthesis transcripts | 14/14 | 13/14 | 0.79 | 0.37 | Pass · routine. Excluded CTPS2 |
| Respiratory complexes III and IV transcripts | 37/37 | 19/19 | 0.92 | 0.51 | Pass · interpretation, flagged, mapping |
| Serine glycine and one-carbon transcripts | 13/13 | 13/13 | 0.81 | 0.54 | Pass · routine |
| TCA cycle enzyme transcripts | 20/20 | 20/20 | 0.78 | 0.04 | Pass · flagged |
| Basal transcription machinery transcripts | 34/34 | 34/34 | 0.67 | 0.15 | Pass · interpretation, flagged |
| Cytosolic ribosomal protein transcripts | 77/76 | 76/76 | 0.94 | 0.88 | Pass · routine |
| Mitochondrial ribosome transcripts | 72/71 | 70/70 | 0.95 | 0.55 | Pass · routine |
| Ribosome biogenesis transcripts | 49/49 | 48/48 | 0.93 | 0.45 | Pass · routine |
| Spliceosome component transcripts | 35/35 | 35/35 | 0.90 | 0.50 | Pass · routine |
| Translation factor transcripts | 28/28 | 28/28 | 0.80 | 0.32 | Pass · flagged |
| tRNA charging enzyme transcripts | 20/20 | 20/20 | 0.79 | 0.53 | Pass · routine |
| Antioxidant response transcripts | 13/14 | 13/13 | 0.45 | 0.25 | Pass · interpretation, flagged |
| Apoptosis regulator transcripts | 14/16 | 13/13 | 0.64 | 0.22 | Pass · interpretation, flagged |
| Heat shock and chaperone transcripts | 13/12 | 12/12 | 0.79 | 0.32 | Pass · flagged |
| Hypoxia-responsive transcripts | 12/12 | 10/10 | 0.51 | 0.02 | Pass · interpretation, flagged |
| Integrated stress response transcripts | 13/13 | 13/13 | 0.69 | 0.41 | Pass · routine |
| Proteasome subunit transcripts | 31/31 | 31/31 | 0.90 | 0.46 | Pass · routine |
| Unfolded protein response transcripts | 20/20 | 20/20 | 0.56 | 0.23 | Pass · routine |
| Growth-associated MYC target transcripts | 13/14 | 13/13 | 0.95 | 0.54 | Pass · interpretation |
| Immediate early response transcripts | 7/10 | 5/5 | 0.53 | -0.21 | Pass · interpretation, flagged, mapping |
| NF-kB associated response transcripts | 6/7 | 4/5 | 0.62 | -0.06 | Pass · interpretation, flagged, ≤4 markers. Excluded SOD2 |
| TGF-beta and SMAD associated transcripts | 5/7 | 3/4 | — | — | **Fails minimum** · interpretation, ≤4 markers, mapping. Excluded SMAD6 |

## Biological decisions for Chunni and Mohammed

- **G1/S and glycolytic enzymes** retain the original four and nine markers. The two G1/S half-sample rank correlations are 0.59 and 0.56. For glycolysis the same diagnostic is 0.93 in Norman and 0.33 in Wessels. The lower Wessels agreement limits how strongly a difference across interventions can be interpreted. Check each screen’s single-target coverage and sampling variability before attributing it to cell-line biology.
- **TGF-β/SMAD** has ID1, JUNB and SKIL after SMAD6 misses the control detection threshold by one cell. The source lists contain five and seven markers, with four in common. Preserve the unobserved entry and assess a revised definition under a new version if more independent control data or an independently curated list becomes available.
- **NF-κB** meets the minimum at four markers after the removal of SOD2. Its Wessels median half-sample agreement is −0.06. This program is measurable under the coverage rule, but recovering a target ordering here would require stronger evidence.
- **Respiratory complexes III/IV** are what the retained score measures under the upstream ID `oxphos_complex_III_IV_V`. All 19 retained symbols are CYC1, UQCR or COX genes. A separate feature-axis audit identified **15 ATP-related pairs of different symbols** that share the same stable Ensembl ID, including ATP5A1 / ATP5F1A. It also identified matches for G2/M, kinetochore and mitochondrial biogenesis, totaling 18 program-specific candidate pairs. Those candidates require fresh target and control checking before inclusion in a future definition. [Stable-ID crosswalk](../../stats/panel_specs/panel_specs_candidateAliases.csv)
- **Apoptosis, iron/heme and broad stress programs** need cautious endpoint labels. For example, the apoptosis set combines pro-death and survival transcripts. A positive average reports more regulator RNA. Cell death requires an independent phenotype. The unfolded-protein response spans sensors with distinct transcriptional outputs in the Adamson data. Use branch-specific genes for a mechanistic follow-up. [Reactome apoptosis pathway](https://reactome.org/content/detail/R-HSA-109606) · [Adamson et al.](https://pubmed.ncbi.nlm.nih.gov/27984733/)
- **Network dependence** is traceable for all 741 candidate pairs. Among 703 pairs of technically eligible programs, 26 share at least one retained gene. Glycolysis and hypoxia share four. Removing common genes leaves at least four markers at both ends in 700 cases. The three exceptions involve G1/S versus S phase, DNA replication fork, or origin licensing. Report those edges as overlap-sensitive or omit them from a disjoint-marker validation. [Overlap by program pair](../../stats/panel_specs/panel_specs_markerOverlap.csv)

## Reproduce the review

From the repository root, use the project environment with its cohort dependencies and the local expression inputs described in the scoring notebook. The committed membership table can stand in for Chunni’s original registry. The first command is needed only when reconstructing that table from the Drive copy. The feature-axis alias audit uses the local Norman GEO gene list and the Wessels GEO archive. The module help lists path overrides.

```sh
PYTHONPATH=src python -m cdse_panel.shared_programs.manual_dictionary
PYTHONPATH=src python -m cdse_panel.shared_programs.score_shared_programs --control-qc-only
PYTHONPATH=src python -m cdse_panel.shared_programs.review_manual_panels
PYTHONPATH=src python -m cdse_panel.shared_programs.score_shared_programs
PYTHONPATH=src python -m cdse_panel.shared_programs.feature_alias_audit
PYTHONPATH=src python -m cdse_panel.shared_programs.marker_review_figure
```

[Thresholds, hashes and input provenance](../../stats/panel_specs/panel_specs_manifest.json) · [Scoring receipt](../../stats/panel_shift/panel_shift_manifest.json) · [Planned biological scope](panel_plans_biologicalScope.md)
