# Program-feature ablation

Compare contributions from the sum, difference and product of the parent responses.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/input_terms/README.md) · [Analysis notebooks](../../books/input_terms/README.md)

## Python modules

| File | Description |
| --- | --- |
| [input_terms_ablationFolds.py](input_terms_ablationFolds.py) | Fit each fixed residual model on four folds and score its untouched fifth fold per program. |
| [input_terms_ablationMetrics.py](input_terms_ablationMetrics.py) | Summarize OOF losses by endpoint and role, with pair bootstrap and parent-omission contrasts. |
| [input_terms_allowedCells.py](input_terms_allowedCells.py) | Resolve verified single, S, development-double and D barcode lists before indexing any RNA. |
| [input_terms_checkReference.py](input_terms_checkReference.py) | Reproduce earlier target scores and retained legacy endpoints with identical marker lists. |
| [input_terms_evaluateFeatures.py](input_terms_evaluateFeatures.py) | Compare parent-response feature sets on the frozen Norman development pairs. |
| [input_terms_figureStyle.py](input_terms_figureStyle.py) | Figure labels shared by the Norman feature comparisons. |
| [input_terms_matchedCpm.py](input_terms_matchedCpm.py) | Compute marker CPM and the matched control CPM from the treated libraries’ lane mixture. |
| [input_terms_package.py](input_terms_package.py) | Frozen-panel feature ablation on the Norman development pairs. |
| [input_terms_panelMeasurements.py](input_terms_panelMeasurements.py) | Read the frozen cell populations, score fixed endpoints and align each observed double with its parents. |
| [input_terms_plotAblationFolds.py](input_terms_plotAblationFolds.py) | Draw overall out-of-fold error and the incremental feature gain in each fold. |
| [input_terms_plotProgramFeatureGains.py](input_terms_plotProgramFeatureGains.py) | Plot held-out feature gains for the primary and sensitivity RNA programs. |
| [input_terms_renderAblationFigures.py](input_terms_renderAblationFigures.py) | Render the global and program-wise ablation figures from saved development predictions. |
| [input_terms_responseShifts.py](input_terms_responseShifts.py) | Compute each gene’s pseudobulk log2 CPM shift using the treated libraries’ lane mixture. |
| [input_terms_selectedLaneCounts.py](input_terms_selectedLaneCounts.py) | Pool full libraries and frozen marker counts by condition and lane using only whitelisted CSR row spans. |
| [input_terms_verifyAblationReplay.py](input_terms_verifyAblationReplay.py) | Independently replay the saved development fits using augmented least squares. |
