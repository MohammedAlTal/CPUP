# Drug exposure, immune disease and pathway evidence

## Drug combinations with dose-matched singles

The local ComboSciPlex release has 25 A549 pair conditions but only seven pairs match both singles by drug name. The project identified a concentration discrepancy between the paper and public metadata. Record single and double exposure, vehicle, well and time before scoring those combinations. Treat the independent well as the unit of uncertainty. [Existing screen audit](../assay_notes/assay_notes_cohortPreflight.md)

Jiang and colleagues released a human immune-cell dose-combination experiment with single-drug axes and controls for halcinonide and dasatinib. The focused raw-count H5AD is about 773 MB. Audit exact dose combinations, well, time, donor and cell types first. Fit predictors using permitted single-dose curves and any explicitly budgeted training combinations. Hold out full dose combinations. Compare a dose-matched additive baseline, a low-complexity nonlinear surface and the proposed model. Report within-cell-type program shifts separately from changes in cell-type abundance. When comparing D-SPIN itself, give both methods the same combination measurements. [Study](https://doi.org/10.1016/j.cell.2026.04.028) · [Public data](https://data.caltech.edu/records/2cjss-wgh69)

## Immune disease and stimulation

Use donor-by-cell-type program shifts and preserve donor identity across repeated visits. The local Stephenson COVID cohort has 119 people represented; site, disease status, cell composition and repeated collection days can all influence a pooled result. Restrict comparisons to supported site and time strata and reserve whole donors during evaluation. The Kang dataset offers a complementary paired design with untreated and IFNβ-stimulated PBMCs from eight lupus donors. Score interferon and antigen-presentation readouts within donor and cell type, reporting the paired response and between-donor variability. These data address transport and stimulation. They supply no double-gene labels. [Stephenson et al.](https://www.nature.com/articles/s41591-021-01329-2) · [Kang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5784859/)

## Evidence must match the type of connection

| Edge in the analysis | Independent evidence and controls |
|---|---|
| Intracellular program co-response | Disjoint markers, independent technical views, parent omissions, external replication and expression-matched random sets. Curated complex membership or directed SIGNOR records can support a concrete molecular hypothesis. Retain the cell system and experimental endpoint in the annotation. |
| Predictive edge across program panels | Measure the added value of the source block by withholding it on the same pairs and target outcomes. Then compare the graph, rewired graph and no-edge models with identical input measurements. An arrow records direction of prediction. |
| Candidate communication between cell types | Define the sender, receiver, ligand, receptor and downstream readout. Use CellPhoneDB or LIANA+ to annotate candidates, match expression and network degree, and test receiver-program responses in held-out donors or independent stimulus data. |

Avoid using the same pathway resource for both marker selection and validation. Missing database entries carry unknown biological status. Report coverage, evidence type and enrichment versus a matched background. A lineage-specific immune network can then be compared with the intracellular model at the level of program measurement and prediction.

[Reactome](https://reactome.org/download/) · [SIGNOR](https://signor.uniroma2.it/downloads.php) · [CellPhoneDB](https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html) · [LIANA+](https://doi.org/10.1038/s41556-024-01469-w) · [Planning index](../README.md)
