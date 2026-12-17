# Norman–Wessels shared programs

Review the shared manual definitions and their measurable markers across both screens.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/panel_shift/README.md)

## Tables

| File | Description |
| --- | --- |
| [panel_shift_controlGeneQc.csv](panel_shift_controlGeneQc.csv) | Control gene QC. Fields include `gene`, `dataset`, `n_control_cells`, `feature_ids`. |
| [panel_shift_markerProgramWeights.csv](panel_shift_markerProgramWeights.csv) | Marker program weights. Fields include `gene`, `aminoacyl_trna_synthetases`, `ap1_immediate_early`, `apoptosis_regulators`. |
| [panel_shift_normanHalfScores.csv.gz](panel_shift_normanHalfScores.csv.gz) | Norman half scores. Fields include `program_id`, `seed`, `target`, `score_a`. |
| [panel_shift_normanMarkerShifts.csv.gz](panel_shift_normanMarkerShifts.csv.gz) | Norman marker shifts. Fields include `target`, `AARS`, `ABCC1`, `ACACA`. |
| [panel_shift_normanSingleScores.csv](panel_shift_normanSingleScores.csv) | Norman single scores. Fields include `target`, `aminoacyl_trna_synthetases`, `ap1_immediate_early`, `apoptosis_regulators`. |
| [panel_shift_normanTargetSupport.csv](panel_shift_normanTargetSupport.csv) | Norman target support. Fields include `target`, `n_cells`, `total_library_umis`, `n_lanes`. |
| [panel_shift_reviewTable.csv](panel_shift_reviewTable.csv) | Review table. Fields include `program_id`, `program_name`, `domain`, `readout`. |
| [panel_shift_technicalReview.csv](panel_shift_technicalReview.csv) | Technical review. Fields include `dataset`, `program_id`, `n_markers`, `eligible_for_scoring`. |
| [panel_shift_wesselsHalfScores.csv.gz](panel_shift_wesselsHalfScores.csv.gz) | Wessels half scores. Fields include `program_id`, `seed`, `target`, `score_a`. |
| [panel_shift_wesselsMarkerShifts.csv.gz](panel_shift_wesselsMarkerShifts.csv.gz) | Wessels marker shifts. Fields include `target`, `AARS`, `ABCC1`, `ACACA`. |
| [panel_shift_wesselsSingleScores.csv](panel_shift_wesselsSingleScores.csv) | Wessels single scores. Fields include `target`, `aminoacyl_trna_synthetases`, `ap1_immediate_early`, `apoptosis_regulators`. |
| [panel_shift_wesselsTargetSupport.csv](panel_shift_wesselsTargetSupport.csv) | Wessels target support. Fields include `target`, `n_cells`, `total_library_umis`, `n_lanes`. |

## Figures

| Figure | Formats |
| --- | --- |
| Single target repeatability | [PNG](panel_shift_singleTargetRepeatability.png) · [SVG](panel_shift_singleTargetRepeatability.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [panel_shift_manifest.json](panel_shift_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
