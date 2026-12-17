# Joung metadata audit

Document controls and perturbation metadata for a future evaluation. The double outcomes remain sealed.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/joung_audit/README.md)

## Tables

| File | Description |
| --- | --- |
| [joung_audit_conditionCounts.csv](joung_audit_conditionCounts.csv) | Condition counts. Fields include `published_label`, `target_key`, `n_targets`, `n_construct_labels`. |
| [joung_audit_conditionStrata.csv](joung_audit_conditionStrata.csv) | Condition strata. Fields include `TF`, `batch`, `cells`. |
| [joung_audit_geoSamples.csv](joung_audit_geoSamples.csv) | GEO samples. Fields include `accession`, `sample_title`, `source`, `cell_type`. |
| [joung_audit_lowerOrderSupport.csv](joung_audit_lowerOrderSupport.csv) | Lower order support. Fields include `n_targets`, `targets`, `cells`, `single_cell_counts`. |
| [joung_audit_markerAxis.csv](joung_audit_markerAxis.csv) | Marker axis. Fields include `program_id`, `shared_qc_marker_n`, `unique_external_nondirect_n`, `complete_fixed_panel_on_external_axis`. |

## Figures

| Figure | Formats |
| --- | --- |
| Condition support | [PNG](joung_audit_conditionSupport.png) · [SVG](joung_audit_conditionSupport.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [joung_audit_manifest.json](joung_audit_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
