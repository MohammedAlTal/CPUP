# Norman gene-selection control

Compare high-variance genes with genes near co-response cluster centers.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/genes_ranks/README.md) · [Analysis notebooks](../../books/genes_ranks/README.md)

## Tables

| File | Description |
| --- | --- |
| [genes_ranks_foldOverlap.csv](genes_ranks_foldOverlap.csv) | Fold overlap. Fields include `held_target`, `n_training_singles`, `n_training_pairs`, `n_incident_pairs`. |
| [genes_ranks_varianceMarkers.csv.gz](genes_ranks_varianceMarkers.csv.gz) | Variance markers. Fields include `held_target`, `marker_rank`, `gene_index`, `stable_gene_id`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [genes_ranks_selectionManifest.json](genes_ranks_selectionManifest.json) | Selection manifest. Records the inputs, settings or checks saved for this calculation. |
