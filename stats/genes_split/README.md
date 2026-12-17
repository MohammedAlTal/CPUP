# Whole-target holdout

Exclude a perturbation target from both panel construction and model training.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/genes_split/README.md)

## Tables

| File | Description |
| --- | --- |
| [genes_split_memberships.csv.gz](genes_split_memberships.csv.gz) | Memberships. Fields include `gene_index`, `stable_gene_id`, `marker_rank`, `panel_size`. |
| [genes_split_trainingScopes.csv](genes_split_trainingScopes.csv) | Training scopes. Fields include `scope`, `development_fold`, `n_training_pairs`, `n_test_pairs`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [genes_split_heldErrors.npz](genes_split_heldErrors.npz) | Held errors. Arrays include `draws`, `programs`, `held_target`, `target_a`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [genes_split_fitManifest.json](genes_split_fitManifest.json) | Fit manifest. Records the inputs, settings or checks saved for this calculation. |
