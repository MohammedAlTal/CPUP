# External expression data

Supporting measurements from external expression data.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/donor_assay/README.md)

## Tables

| File | Description |
| --- | --- |
| [donor_assay_drugPairPrograms.csv](donor_assay_drugPairPrograms.csv) | Drug pair programs. Fields include `drug_a`, `drug_b`, `program`, `measured`. |
| [donor_assay_drugWells.csv](donor_assay_drugWells.csv) | Drug wells. Fields include `well`, `condition`, `program`, `mean_log2_cpm`. |
| [donor_assay_immuneSiteContrasts.csv](donor_assay_immuneSiteContrasts.csv) | Immune site contrasts. Fields include `site`, `program`, `n_healthy`, `n_disease`. |
| [donor_assay_immuneSiteSupport.csv](donor_assay_immuneSiteSupport.csv) | Immune site support. Fields include `site`, `status`, `n_all_donors`, `n_all_cells`. |
| [donor_assay_panelCoverage.csv](donor_assay_panelCoverage.csv) | Panel coverage. Fields include `cohort`, `program`, `expected`, `unique_matches`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [donor_assay_manifest.json](donor_assay_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
