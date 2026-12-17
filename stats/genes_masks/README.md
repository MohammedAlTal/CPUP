# Marker-masking experiment

Remove program markers or matched random genes and compare representation measurements.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/genes_masks/README.md) · [Analysis notebooks](../../books/genes_masks/README.md)

## Tables

| File | Description |
| --- | --- |
| [genes_masks_cellPredictions.csv.gz](genes_masks_cellPredictions.csv.gz) | Cell predictions. Fields include `barcode`, `target`, `gemgroup`, `role`. |
| [genes_masks_contrasts.csv](genes_masks_contrasts.csv) | Contrasts. Fields include `model`, `metric`, `contrast`, `program_a`. |
| [genes_masks_matches.csv](genes_masks_matches.csv) | Matches. Fields include `mask`, `panel_id`, `marker`, `matched_gene`. |
| [genes_masks_outerFits.csv](genes_masks_outerFits.csv) | Outer fits. Fields include `fold`, `alpha`, `n_train_cells`, `n_evaluation_cells`. |
| [genes_masks_programMetrics.csv](genes_masks_programMetrics.csv) | Program metrics. Fields include `panel_id`, `n_targets`, `shift_mae`, `shift_rmse`. |
| [genes_masks_programRelationships.csv](genes_masks_programRelationships.csv) | Program relationships. Fields include `program_a`, `program_b`, `n_targets`, `measured_rho`. |
| [genes_masks_ridgeValidation.csv](genes_masks_ridgeValidation.csv) | Ridge validation. Fields include `fold`, `inner_fold`, `alpha`, `target`. |
| [genes_masks_summary.csv](genes_masks_summary.csv) | Summary. Fields include `model`, `mask`, `mean_shift_rho`, `mean_shift_mae`. |
| [genes_masks_targetShifts.csv](genes_masks_targetShifts.csv) | Target shifts. Fields include `target`, `fold`, `panel_id`, `n_cells`. |
| [genes_masks_tokenAudit.csv](genes_masks_tokenAudit.csv) | Token audit. Fields include `mask`, `cells`, `genes_removed`, `mean_detected_removed`. |

## Figures

| Figure | Formats |
| --- | --- |
| Contrasts | [PNG](genes_masks_figuresContrasts.png) · [SVG](genes_masks_figuresContrasts.svg) |
| Readout | [PNG](genes_masks_figuresReadout.png) · [SVG](genes_masks_figuresReadout.svg) |
| Relationships | [PNG](genes_masks_figuresRelationships.png) · [SVG](genes_masks_figuresRelationships.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [genes_masks_manifest.json](genes_masks_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
