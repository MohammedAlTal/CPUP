# Models with random panels

Fit the same model comparisons with matched random gene panels.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/match_model/README.md)

## Tables

| File | Description |
| --- | --- |
| [match_model_drawErrors.csv](match_model_drawErrors.csv) | Draw errors. Fields include `dataset`, `family`, `draw`, `n_pairs`. |
| [match_model_normanGeneStrata.csv.gz](match_model_normanGeneStrata.csv.gz) | Norman gene strata. Fields include `stable_gene_id`, `stratum`, `control_detection`, `control_log2_1p_cpm`. |
| [match_model_normanMatching.csv.gz](match_model_normanMatching.csv.gz) | Norman matching. Fields include `draw`, `screen`, `family`, `donor_hash`. |
| [match_model_pairErrors.csv.gz](match_model_pairErrors.csv.gz) | Pair errors. Fields include `dataset`, `family`, `draw`, `target_a`. |
| [match_model_wesselsGeneStrata.csv.gz](match_model_wesselsGeneStrata.csv.gz) | Wessels gene strata. Fields include `stable_gene_id`, `stratum`, `control_detection`, `control_log2_1p_cpm`. |
| [match_model_wesselsMatching.csv.gz](match_model_wesselsMatching.csv.gz) | Wessels matching. Fields include `draw`, `screen`, `family`, `donor_hash`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [match_model_fitReceipt.json](match_model_fitReceipt.json) | Fit receipt. Records the inputs, settings or checks saved for this calculation. |
