# Graph-guided prediction

Assess whether program relationships help predict hidden outcomes.

[Results and figures](../README.md) · [Repository guide](../../README.md)

## Tables

| File | Description |
| --- | --- |
| [graph_guide_contrasts.csv](graph_guide_contrasts.csv) | Contrasts. Fields include `scope`, `panel_id`, `n_pairs`, `first`. |
| [graph_guide_edgeContrasts.csv](graph_guide_edgeContrasts.csv) | Edge contrasts. Fields include `first`, `second`, `program_a`, `program_b`. |
| [graph_guide_errors.csv](graph_guide_errors.csv) | Errors. Fields include `scope`, `panel_id`, `n_pairs`, `model`. |
| [graph_guide_neighbors.csv](graph_guide_neighbors.csv) | Neighbors. Fields include `panel_id`, `candidate`, `neighbor`, `training_pairs`. |
| [graph_guide_pairLosses.csv](graph_guide_pairLosses.csv) | Pair losses. Fields include `target_a`, `target_b`, `addition`, `own`. |
| [graph_guide_parentHoldouts.csv](graph_guide_parentHoldouts.csv) | Parent holdouts. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [graph_guide_predictions.csv](graph_guide_predictions.csv) | Predictions. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [graph_guide_randomMaps.csv](graph_guide_randomMaps.csv) | Random maps. Fields include `g1s_replication`, `mhci_loading`, `glycolytic_enzymes`, `erythroid_output`. |
| [graph_guide_relationships.csv](graph_guide_relationships.csv) | Relationships. Fields include `model`, `program_a`, `program_b`, `n_pairs`. |
| [graph_guide_tuning.csv](graph_guide_tuning.csv) | Tuning. Fields include `holdout`, `panel_id`, `model`, `penalty`. |
| [graph_guide_tuningSensitivity.csv](graph_guide_tuningSensitivity.csv) | Tuning sensitivity. Fields include `rule`, `panel_id`, `own`, `all`. |

## Figures

| Figure | Formats |
| --- | --- |
| Cells | [PNG](graph_guide_figuresCells.png) · [SVG](graph_guide_figuresCells.svg) |
| Masking networks | [PNG](graph_guide_figuresMaskingNetworks.png) · [SVG](graph_guide_figuresMaskingNetworks.svg) |
| Networks | [PNG](graph_guide_figuresNetworks.png) · [SVG](graph_guide_figuresNetworks.svg) |
| Selection | [PNG](graph_guide_figuresSelection.png) · [SVG](graph_guide_figuresSelection.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [graph_guide_manifest.json](graph_guide_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
