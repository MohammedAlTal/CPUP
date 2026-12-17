# scGPT representations

Assess program readout from pretrained scGPT cell embeddings.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/embed_scgpt/README.md) · [Analysis notebooks](../../books/embed_scgpt/README.md)

## Tables

| File | Description |
| --- | --- |
| [embed_scgpt_cellPredictions.csv.gz](embed_scgpt_cellPredictions.csv.gz) | Cell predictions. Fields include `barcode`, `target`, `gemgroup`, `role`. |
| [embed_scgpt_embeddingBarcodes.csv](embed_scgpt_embeddingBarcodes.csv) | Embedding barcodes. Fields include `barcode`. |
| [embed_scgpt_outerFits.csv](embed_scgpt_outerFits.csv) | Outer fits. Fields include `fold`, `alpha`, `n_train_targets`, `n_heldout_targets`. |
| [embed_scgpt_programMetrics.csv](embed_scgpt_programMetrics.csv) | Program metrics. Fields include `panel_id`, `n_targets`, `shift_mae`, `shift_rmse`. |
| [embed_scgpt_programRelationships.csv](embed_scgpt_programRelationships.csv) | Program relationships. Fields include `program_a`, `program_b`, `n_targets`, `measured_rho`. |
| [embed_scgpt_readoutParameters.csv.gz](embed_scgpt_readoutParameters.csv.gz) | Readout parameters. Fields include `fold`, `alpha`, `panel_id`, `coordinate`. |
| [embed_scgpt_ridgeValidation.csv](embed_scgpt_ridgeValidation.csv) | Ridge validation. Fields include `fold`, `inner_fold`, `alpha`, `target`. |
| [embed_scgpt_targetShifts.csv](embed_scgpt_targetShifts.csv) | Target shifts. Fields include `target`, `fold`, `panel_id`, `n_cells`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [embed_scgpt_embeddings.npy](embed_scgpt_embeddings.npy) | Embeddings. |

## Figures

| Figure | Formats |
| --- | --- |
| Program readout | [PNG](embed_scgpt_figuresProgramReadout.png) · [SVG](embed_scgpt_figuresProgramReadout.svg) |
| Program relationships | [PNG](embed_scgpt_figuresProgramRelationships.png) · [SVG](embed_scgpt_figuresProgramRelationships.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [embed_scgpt_manifest.json](embed_scgpt_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
