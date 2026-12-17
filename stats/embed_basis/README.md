# RNA and PCA validation

Compare direct RNA program measurements with PCA-derived predictions.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/embed_basis/README.md) · [Analysis notebooks](../../books/embed_basis/README.md)

## Tables

| File | Description |
| --- | --- |
| [embed_basis_cellPredictions.csv.gz](embed_basis_cellPredictions.csv.gz) | Cell predictions. Fields include `barcode`, `target`, `gemgroup`, `role`. |
| [embed_basis_cells.csv](embed_basis_cells.csv) | Cells. Fields include `barcode`, `target`, `gemgroup`, `construct`. |
| [embed_basis_genes.csv.gz](embed_basis_genes.csv.gz) | Genes. Fields include `ensembl_id`, `symbol`, `vocab_id`. |
| [embed_basis_halfShifts.csv](embed_basis_halfShifts.csv) | Half shifts. Fields include `target`, `fold`, `panel_id`, `n_cells`. |
| [embed_basis_innerFits.csv](embed_basis_innerFits.csv) | Inner fits. Fields include `fold`, `inner_fold`, `n_train_cells`, `n_evaluation_cells`. |
| [embed_basis_innerTargetFolds.csv](embed_basis_innerTargetFolds.csv) | Inner target folds. Fields include `fold`, `target`, `inner_fold`. |
| [embed_basis_markerCoverage.csv](embed_basis_markerCoverage.csv) | Marker coverage. Fields include `panel_id`, `marker`, `geo_feature_rows`, `in_vocabulary`. |
| [embed_basis_outerFits.csv](embed_basis_outerFits.csv) | Outer fits. Fields include `fold`, `alpha`, `n_train_cells`, `n_evaluation_cells`. |
| [embed_basis_programMetrics.csv](embed_basis_programMetrics.csv) | Program metrics. Fields include `panel_id`, `n_targets`, `shift_mae`, `shift_rmse`. |
| [embed_basis_programRelationships.csv](embed_basis_programRelationships.csv) | Program relationships. Fields include `program_a`, `program_b`, `n_targets`, `measured_rho`. |
| [embed_basis_readoutParameters.csv](embed_basis_readoutParameters.csv) | Readout parameters. Fields include `fold`, `panel_id`, `alpha`, `component`. |
| [embed_basis_ridgeValidation.csv](embed_basis_ridgeValidation.csv) | Ridge validation. Fields include `fold`, `inner_fold`, `alpha`, `target`. |
| [embed_basis_targetShifts.csv](embed_basis_targetShifts.csv) | Target shifts. Fields include `target`, `fold`, `panel_id`, `n_cells`. |
| [embed_basis_ucellScores.csv.gz](embed_basis_ucellScores.csv.gz) | Ucell scores. Fields include `barcode`, `g1s_replication`, `mhci_loading`, `glycolytic_enzymes`. |

## Figures

| Figure | Formats |
| --- | --- |
| Program readout | [PNG](embed_basis_figuresProgramReadout.png) · [SVG](embed_basis_figuresProgramReadout.svg) |
| Program relationships | [PNG](embed_basis_figuresProgramRelationships.png) · [SVG](embed_basis_figuresProgramRelationships.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [embed_basis_manifest.json](embed_basis_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
