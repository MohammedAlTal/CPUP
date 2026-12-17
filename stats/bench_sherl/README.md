# SHERLOCK comparison

Compare methods under the specified SHERLOCK evaluation.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/bench_sherl/README.md)

## Tables

| File | Description |
| --- | --- |
| [bench_sherl_programCoverage.csv](bench_sherl_programCoverage.csv) | Markers measured by the released SHERLOCK decoder for each of the 32 frozen programs. |
| [bench_sherl_interactionLabels.csv](bench_sherl_interactionLabels.csv) | Interaction labels. Fields include `combination`, `genetic_interaction`. |
| [bench_sherl_pairDiagnostics.csv](bench_sherl_pairDiagnostics.csv) | Pair diagnostics. Fields include `combination`, `method`, `cells`, `within_pair_pearson`. |
| [bench_sherl_reportedRuns.csv](bench_sherl_reportedRuns.csv) | Reported runs. Fields include `source`, `run`, `pooled_pearson`. |
| [bench_sherl_scores.csv](bench_sherl_scores.csv) | Scores. Fields include `method`, `pooled_pearson`, `source`, `rank`. |
| [bench_sherl_split.csv](bench_sherl_split.csv) | Split. Fields include `combination`, `group`, `cells`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [bench_sherl_predictions.npz](bench_sherl_predictions.npz) | Predictions. Arrays include `labels`, `genes`, `cdse_ridge`, `additive_model`. |
| [bench_sherl_profiles.npz](bench_sherl_profiles.npz) | Profiles. Arrays include `labels`, `genes`, `n_cells`, `effects`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [bench_sherl_manifest.json](bench_sherl_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
