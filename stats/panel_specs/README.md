# Shared-program definitions

Cross-screen names, marker lists and eligibility decisions for the shared programs.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/panel_specs/README.md) · [Analysis notebooks](../../books/panel_specs/README.md)

## Tables

| File | Description |
| --- | --- |
| [panel_specs_candidateAliases.csv](panel_specs_candidateAliases.csv) | Candidate aliases. Fields include `program_id`, `norman_symbol`, `wessels_symbol`, `ensembl_id`. |
| [panel_specs_definitions.csv](panel_specs_definitions.csv) | Definitions. Fields include `program_id`, `program_name`, `norman_source_markers`, `norman_source_n`. |
| [panel_specs_geneMembership.csv](panel_specs_geneMembership.csv) | Gene membership. Fields include `program_id`, `gene`, `in_norman_definition`, `in_wessels_definition`. |
| [panel_specs_markerOverlap.csv](panel_specs_markerOverlap.csv) | Marker overlap. Fields include `program_a`, `program_b`, `eligible_pair`, `n_shared`. |
| [panel_specs_panelReview.csv](panel_specs_panelReview.csv) | Panel review. Fields include `program_id`, `program_name`, `domain`, `readout`. |

## Figures

| Figure | Formats |
| --- | --- |
| Marker review | [PNG](panel_specs_markerReview.png) · [SVG](panel_specs_markerReview.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [panel_specs_manifest.json](panel_specs_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
