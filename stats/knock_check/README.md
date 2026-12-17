# Shared-program knockdown replication

Check which Norman program relationships recur in Wessels.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/knock_check/README.md)

## Tables

| File | Description |
| --- | --- |
| [knock_check_eventCutoffs.csv](knock_check_eventCutoffs.csv) | Event cutoffs. Fields include `program_id`, `log_on_log_cutoff`, `linear_on_log_cutoff`, `log_on_cpm_cutoff`. |
| [knock_check_figuresNetworkNodeCoordinates.csv](knock_check_figuresNetworkNodeCoordinates.csv) | Network node coordinates. Fields include `program_id`, `label`, `tier`, `x`. |
| [knock_check_fullResiduals.csv.gz](knock_check_fullResiduals.csv.gz) | Full residuals. Fields include `pair_id`, `program_id`, `development_fold`, `log_on_log_residual`. |
| [knock_check_guideOrderResiduals.csv.gz](knock_check_guideOrderResiduals.csv.gz) | Guide order residuals. Fields include `pair_id`, `program_id`, `development_fold`, `log_on_log_residual`. |
| [knock_check_halfResiduals.csv.gz](knock_check_halfResiduals.csv.gz) | Half residuals. Fields include `pair_id`, `program_id`, `development_fold`, `log_on_log_residual`. |
| [knock_check_linkComparison.csv](knock_check_linkComparison.csv) | Link comparison. Fields include `program_a`, `program_b`, `program_a_label`, `program_b_label`. |
| [knock_check_linkCorrelations.csv.gz](knock_check_linkCorrelations.csv.gz) | Link correlations. Fields include `program_a`, `program_b`, `design`, `seed`. |
| [knock_check_pairProgramDecisions.csv.gz](knock_check_pairProgramDecisions.csv.gz) | Pair program decisions. Fields include `pair_id`, `program_id`, `development_fold`, `log_on_log_residual`. |
| [knock_check_pairSupport.csv](knock_check_pairSupport.csv) | Pair support. Fields include `target_a`, `target_b`, `n_cells`, `single_a_cells`. |
| [knock_check_programSelfCorrelations.csv](knock_check_programSelfCorrelations.csv) | Program self correlations. Fields include `design`, `seed`, `program_id`, `n_pairs`. |
| [knock_check_rankComparison.csv](knock_check_rankComparison.csv) | Rank comparison. Fields include `wessels_rank`, `norman_rank`, `program_id`, `endpoint_label`. |

## Figures

| Figure | Formats |
| --- | --- |
| Link evidence heatmap | [PNG](knock_check_figuresLinkEvidenceHeatmap.png) · [SVG](knock_check_figuresLinkEvidenceHeatmap.svg) |
| Norman Wessels networks | [PNG](knock_check_figuresNormanWesselsNetworks.png) · [SVG](knock_check_figuresNormanWesselsNetworks.svg) |
| Norman Wessels programs | [PNG](knock_check_figuresNormanWesselsPrograms.png) · [SVG](knock_check_figuresNormanWesselsPrograms.svg) |
| Program link replication | [PNG](knock_check_figuresProgramLinkReplication.png) · [SVG](knock_check_figuresProgramLinkReplication.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [knock_check_evaluationManifest.json](knock_check_evaluationManifest.json) | Evaluation manifest. Records the inputs, settings or checks saved for this calculation. |
| [knock_check_measurementManifest.json](knock_check_measurementManifest.json) | Measurement manifest. Records the inputs, settings or checks saved for this calculation. |
