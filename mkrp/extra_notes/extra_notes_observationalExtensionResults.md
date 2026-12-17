# External RNA measurements in drug-treated cells and immune donors

## A549 drug combinations

Seven ComboSciPlex combinations had both single-drug conditions available by name in the A549 experiment. The analysis used all three exclusive wells per condition, including three vehicle wells. Of 32 frozen programs, 31 had complete, unique stable-gene ID coverage. One spliceosome marker was absent, so we excluded the entire spliceosome program by the prespecified coverage rule. The result is **217 pair–program contrasts**. [Registered design](extra_notes_observationalExtensionProtocol.md) · [Panel coverage](../../stats/donor_assay/donor_assay_panelCoverage.csv) · [All 217 contrasts](../../stats/donor_assay/donor_assay_drugPairPrograms.csv)

| Drug pair | Median measured departure across 31 programs (log₂) | Minimum to maximum | Programs staying positive / negative under all well omissions |
|---|---:|---:|---:|
| Alvespimycin + Panobinostat | +0.658 | −0.397 to +2.660 | 29 / 1 |
| Alvespimycin + SRT2104 | +0.163 | −0.142 to +0.966 | 24 / 1 |
| Dacinostat + Dasatinib | +0.352 | +0.021 to +0.898 | 28 / 0 |
| Dasatinib + Givinostat | +0.187 | −0.206 to +0.841 | 19 / 4 |
| Dasatinib + Panobinostat | +0.505 | −0.076 to +1.434 | 30 / 1 |
| Givinostat + SRT2104 | +0.094 | −0.226 to +0.276 | 20 / 1 |
| Panobinostat + SRT2104 | +0.164 | −0.410 to +0.393 | 23 / 4 |

The largest observed absolute contrast was G1/S RNA under alvespimycin + panobinostat. It fell 1.838 log₂ units relative to vehicle. The single conditions fell 1.703 and 2.795, giving an expected decline of 4.498 and a departure of **+2.660 log₂ units**. The departure ranged from +2.222 to +2.895 after single-well omission. Across all seven pairs, 185/217 program contrasts retained the same sign in all 12 one-well omissions. These are descriptive checks on the available wells. Several programs share markers, comparisons reuse vehicle wells, and some pairs share a single-drug measurement. [Well scores](../../stats/donor_assay/donor_assay_drugWells.csv)

The study reports 1 µM for the combination experiment, while the deposited A549 sample annotation lists 10 µM. The local file lacks per-condition dose and exposure fields that could resolve the disagreement or confirm dose matching across arms. The data show how the measured RNA differs from adding the name-matched single-drug responses. A pharmacological interaction test would need verified exposure, a dose-appropriate null, and sufficient independent combinations for evaluation. [Lotfollahi et al., Molecular Systems Biology](https://doi.org/10.15252/msb.202211517) · [A549 BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMN29254084)

## Stephenson donor comparison

The supplied PBMC subset contains 62,509 cells, 119 donors, three sites and 16,299 features. Twenty-one of 32 programs, including all nine glycolytic-enzyme markers, had complete stable-ID coverage. The local file has a nonnegative, noninteger expression matrix, log1p preprocessing metadata, and no raw-count layer. We report its stored expression units. Library size and a conversion to the count-based log₂ CPM scale of our genetic screens are unavailable from these annotations. [Coverage and scale check](../../stats/donor_assay/donor_assay_manifest.json) · [Public study](https://doi.org/10.1038/s41591-021-01329-2)

We fixed one cell type and visit, CD14-positive monocytes at the recorded D0 visit. We averaged the nine markers within a cell and the cell scores within a donor. Each donor then contributed once to its site and status group. Two sites had ≥5 donors with ≥20 monocytes in each comparison group. Sanger had disease samples only. The separate LPS observations were outside the prespecified comparison. [Donor and cell counts](../../stats/donor_assay/donor_assay_immuneSiteSupport.csv)

| Site | Healthy / disease donors | Healthy median | Disease median | Disease minus healthy |
|---|---:|---:|---:|---:|
| Cambridge | 9 / 12 | 0.7763 | 0.7805 | +0.0043 |
| Ncl | 12 / 37 | 0.8200 | 0.9044 | +0.0843 |

Glycolytic-marker RNA was similar between the two Cambridge groups and higher in the Ncl disease group on this processed scale. D0 is the study's collection-day label, and the comparison is an unadjusted description of these donors. Differences in recruitment and clinical composition could contribute. There are no labeled double perturbations or corresponding single arms, so this cohort cannot validate the genetic-pair predictor. The released tables contain aggregate group counts and medians. [Site contrasts](../../stats/donor_assay/donor_assay_immuneSiteContrasts.csv) · [Immune cohort methods](https://doi.org/10.1038/s41591-021-01329-2)

## Reproduction

With the two local input files at their original paths under `data/h5ad`, run `PYTHONPATH=src python -m cdse_panel.external_expression.review_external_expression` from the repository root. The code checks the A549 count-layer denominator against the archived per-cell totals and writes source hashes and the immune matrix scale audit. [Code](../../codes/donor_assay/donor_assay_reviewExternalExpression.py) · [Source hashes](../../stats/donor_assay/donor_assay_manifest.json)
