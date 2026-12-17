# What each screen can test

Use Norman for development, Wessels for a second test of the statistical procedure in a different biological setting, and ComboSciPlex for a small descriptive check. Keep error estimates and program definitions specific to each screen. The counts below distinguish the published designs from the supplied files.

## Norman · K562 activation

The authors selected 132 gene pairs for transcriptomic profiling. The project recovered 131 distinct eligible pairs with matching singles after processing the release. Retain the 104 development pairs and five folds. The other 27 pairs have already contributed to the reported v1 evaluation. [Norman et al., 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6746554/) · [GSE133344](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344) · [Pair release](../score_notes/score_notes_pairSplit.md)

The two control counts in the panel notes refer to different selections. All four double-negative constructs yield 9,702 singlets. Excluding the 2,427 cells assigned to `NegCtrl1_NegCtrl0` gives the 7,275 project controls. Use the existing single-response control pool for independent panel screening and record when a learned panel used controls reserved for other roles. [Construct selection and matching](assay_notes_interventionsAndControls.md)

## Wessels · THP-1 RNA knockdown

The paper describes 26 regulators plus two control genes, 158 pairs and a separate non-targeting reference. In the supplied 30,707-cell file, 28 single-gene labels account for 2,188 cells. Only 26 of those labels occur in pairs. ATXN7L3 and CD14 appear only as singles. The 424 non-targeting cells span four lanes. Keep these distinct from the single-gene conditions. [Wessels et al., Fig. 4](https://doi.org/10.1038/s41592-022-01705-x) · [GSE213957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213957)

All 158 pairs have both single labels. Requiring at least 30 cells per double and each parent leaves **136 candidate pairs involving 24 parents** before further QC. MYB has 15 cells and MED13L has 27, excluding 16 and five pairs respectively. DOT1L + SSRP1 has 29 cells. Count the 24 parents explicitly when interpreting generalization. Multiple pairs reuse the same single measurement.

Group technical replicates in the same fold. The local array identifiers show two versions for 141 pairs and one for 17. For the new comparison, quantify agreement across array versions where possible, in addition to splitting cells. Stratify reference controls by lane and check sensitivity to the small lane pools. Map VPRBP to DCAF1 for marker exclusion. That alias appears in the flagged Wessels TP53_up set. [NCBI Gene 9730](https://www.ncbi.nlm.nih.gov/gene/9730)

Freeze the endpoint rules and comparison using controls and singles, then evaluate with Wessels-specific training folds and scales. This tests whether the procedure works in a second context. A claim about transferring fitted coefficients would require a separate experiment with aligned endpoints and a model fixed before seeing Wessels outcomes.

## ComboSciPlex · A549 drug response

The local file has 32 conditions across 96 wells, with three wells per condition. Six single drugs and one vehicle condition accompany 25 combinations. **Seven** combinations have both parents in the same file. Evaluate these descriptively at the well level, keeping every well of a condition together. The supplied cell-level split divides some conditions across groups. A drug-response program shift alone cannot establish pharmacological synergy. [Lotfollahi et al., Fig. 3](https://link.springer.com/article/10.15252/msb.202211517) · [GSE206741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206741)

The paper reports 1 µM per compound and the GEO sample record reports 10 µM. Use within-file treatment labels and resolve the dose discrepancy before importing external single-drug measurements or making dose-specific claims. [Published methods](https://link.springer.com/article/10.15252/msb.202211517) · [GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6261629)

[Draft map](../README.md) · [Independent K562 singles](assay_notes_externalReplication.md)
