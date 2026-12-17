# Wessels gene-selection control

Compare high variance and co-response cluster-center selection in Wessels.

[Results and figures](../README.md) · [Repository guide](../../README.md)

## Tables

| File | Description |
| --- | --- |
| [knock_ranks_centerMarkers.csv.gz](knock_ranks_centerMarkers.csv.gz) | Center markers. Fields include `gene_index`, `stable_gene_id`, `marker_rank`, `panel_size`. |
| [knock_ranks_foldOverlap.csv](knock_ranks_foldOverlap.csv) | Fold overlap. Fields include `held_target`, `n_training_singles`, `n_training_pairs`, `n_incident_pairs`. |
| [knock_ranks_varianceMarkers.csv.gz](knock_ranks_varianceMarkers.csv.gz) | Variance markers. Fields include `held_target`, `marker_rank`, `gene_index`, `stable_gene_id`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [knock_ranks_selectionManifest.json](knock_ranks_selectionManifest.json) | Selection manifest. Records the inputs, settings or checks saved for this calculation. |
