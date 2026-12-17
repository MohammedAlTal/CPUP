# scGPT representations

Assess program readout from pretrained scGPT cell embeddings.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/embed_scgpt/README.md) · [Analysis notebooks](../../books/embed_scgpt/README.md)

## Python modules

| File | Description |
| --- | --- |
| [embed_scgpt_compareScgptPrograms.py](embed_scgpt_compareScgptPrograms.py) | Reuse the lane-matched RNA endpoint and join the two readouts only after checking their references. |
| [embed_scgpt_encodeScgptCells.py](embed_scgpt_encodeScgptCells.py) | Embed ordered raw-count rows with the frozen CLS encoder and return unit vectors. |
| [embed_scgpt_encodeScgptCohort.py](embed_scgpt_encodeScgptCohort.py) | Verify the first 64 cells, then encode and cache the remaining cells in barcode order. |
| [embed_scgpt_fitScgptReadout.py](embed_scgpt_fitScgptReadout.py) | Tune and fit embedding readouts on the frozen target folds and predict each unseen target. |
| [embed_scgpt_loadScgptEncoder.py](embed_scgpt_loadScgptEncoder.py) | Load and compare every frozen encoder tensor to the verified whole-human checkpoint. |
| [embed_scgpt_plotScgptReadout.py](embed_scgpt_plotScgptReadout.py) | Show directly labeled out-of-fold ranking and error alongside the measured RNA references. |
| [embed_scgpt_plotScgptRelationships.py](embed_scgpt_plotScgptRelationships.py) | Compare the six measured and predicted correlations on a common scale with signed readout errors. |
| [embed_scgpt_prepareScgptInputs.py](embed_scgpt_prepareScgptInputs.py) | Verify the frozen RNA/PCA reference and reconstruct its exact sparse count matrix. |
| [embed_scgpt_scgptAnalysis.py](embed_scgpt_scgptAnalysis.py) | Embed the matched Norman cohort, fit target-held-out RNA readouts and publish the comparison. |
| [embed_scgpt_scgptCellTokens.py](embed_scgpt_scgptCellTokens.py) | Bin positive gene counts, sample up to 1,199 gene tokens, and prepend CLS. |
| [embed_scgpt_scgptCheckpointFiles.py](embed_scgpt_scgptCheckpointFiles.py) | Fetch missing pinned files and check their hashes before loading weights. |
| [embed_scgpt_scgptCli.py](embed_scgpt_scgptCli.py) | Read compute and cache options and run the frozen scGPT comparison. |
