# Recovery of nonadditive genes

Evaluate retrieval of gene responses that depart from the additive prediction.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/event_ranks/README.md) · [Analysis notebooks](../../books/event_ranks/README.md)

## Tables

| File | Description |
| --- | --- |
| [event_ranks_checks.csv](event_ranks_checks.csv) | Checks. Fields include `endpoint`, `split`, `method`, `stratum`. |
| [event_ranks_contrasts.csv](event_ranks_contrasts.csv) | Contrasts. Fields include `endpoint`, `reference`, `change`, `lower_95`. |
| [event_ranks_measurements.csv](event_ranks_measurements.csv) | Measurements. Fields include `endpoint`, `split`, `train_n`, `threshold`. |
| [event_ranks_pairCounts.csv](event_ranks_pairCounts.csv) | Pair counts. Fields include `endpoint`, `split`, `method`, `pair`. |
| [event_ranks_recall.csv](event_ranks_recall.csv) | Recall. Fields include `method`, `fdp`, `tpr`, `rank`. |
| [event_ranks_splits.csv](event_ranks_splits.csv) | Splits. Fields include `endpoint`, `split`, `method`, `pairs`. |
| [event_ranks_summary.csv](event_ranks_summary.csv) | Summary. Fields include `endpoint`, `method`, `pairs`, `positives`. |
| [event_ranks_top100.csv](event_ranks_top100.csv) | Top100. Fields include `endpoint`, `split`, `method`, `rank`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [event_ranks_partnerPredictions.npz](event_ranks_partnerPredictions.npz) | Partner predictions. Arrays include `Norman1_pairs`, `Norman_genes`, `Norman1_score`, `Norman1_direction`. |

## Figures

| Figure | Formats |
| --- | --- |
| Benchmark | [PNG](event_ranks_figuresBenchmark.png) · [SVG](event_ranks_figuresBenchmark.svg) |
| Method | [PNG](event_ranks_figuresMethod.png) · [SVG](event_ranks_figuresMethod.svg) |
| Transfer | [PNG](event_ranks_figuresTransfer.png) · [SVG](event_ranks_figuresTransfer.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [event_ranks_figuresManifest.json](event_ranks_figuresManifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
| [event_ranks_manifest.json](event_ranks_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
