# Linear and log-scale addition

Compare the sum of the two single perturbations on linear CPM and log₂ RNA scales.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/shift_scale/README.md)

## Tables

| File | Description |
| --- | --- |
| [shift_scale_boundaryMarkers.csv](shift_scale_boundaryMarkers.csv) | Boundary markers. Fields include `pair_id`, `stable_gene_id`, `in_primary`, `reference_cpm`. |
| [shift_scale_boundarySummary.csv](shift_scale_boundarySummary.csv) | Boundary summary. Fields include `role`, `null`, `n_pair_genes`, `n_negative`. |
| [shift_scale_eventCutoffs.csv](shift_scale_eventCutoffs.csv) | Event cutoffs. Fields include `program_id`, `archived_log_cutoff`, `log_on_log_cutoff`, `linear_on_log_cutoff`. |
| [shift_scale_eventLabels.csv](shift_scale_eventLabels.csv) | Event labels. Fields include `pair_id`, `target_a`, `target_b`, `development_fold`. |
| [shift_scale_eventOverlap.csv](shift_scale_eventOverlap.csv) | Event overlap. Fields include `role`, `comparison`, `direction`, `reference_large`. |
| [shift_scale_foldErrors.csv](shift_scale_foldErrors.csv) | Fold errors. Fields include `development_fold`, `log_mae`, `linear_mae`, `n_pairs`. |
| [shift_scale_pairErrors.csv](shift_scale_pairErrors.csv) | Pair errors. Fields include `development_fold`, `pair_id`, `target_a`, `target_b`. |
| [shift_scale_persistentDepartures.csv](shift_scale_persistentDepartures.csv) | Persistent departures. Fields include `role`, `comparison`, `direction`, `rank`. |
| [shift_scale_primaryPersistent.csv](shift_scale_primaryPersistent.csv) | Primary persistent. Fields include `direction`, `rank`, `pair_id`, `program_id`. |
| [shift_scale_programErrors.csv](shift_scale_programErrors.csv) | Program errors. Fields include `program_id`, `endpoint_label`, `log_mae`, `linear_mae`. |
| [shift_scale_programForecasts.csv](shift_scale_programForecasts.csv) | Program forecasts. Fields include `pair_id`, `target_a`, `target_b`, `development_fold`. |
| [shift_scale_scaleErrors.csv](shift_scale_scaleErrors.csv) | Scale errors. Fields include `role`, `support`, `score_space`, `n_pairs`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [shift_scale_markerCpm.npz](shift_scale_markerCpm.npz) | Marker CPM. Arrays include `stable_gene_ids`, `single_conditions`, `single_cpm`, `single_ref_cpm`. |

## Figures

| Figure | Formats |
| --- | --- |
| Addition scales | [PNG](shift_scale_figuresAdditionScales.png) · [SVG](shift_scale_figuresAdditionScales.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [shift_scale_evaluationManifest.json](shift_scale_evaluationManifest.json) | Evaluation manifest. Records the inputs, settings or checks saved for this calculation. |
| [shift_scale_measurementManifest.json](shift_scale_measurementManifest.json) | Measurement manifest. Records the inputs, settings or checks saved for this calculation. |
