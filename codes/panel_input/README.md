# Cross-panel inputs

Pair the observed program measurements with outcomes scored in separate cells.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/panel_input/README.md)

## Python modules

| File | Description |
| --- | --- |
| [panel_input_auditPairViews.py](panel_input_auditPairViews.py) | Check disjoint cell sets and save counts and barcode digests by assay role for each side. |
| [panel_input_buildInputs.py](panel_input_buildInputs.py) | Build gene-disjoint observed and hidden panel measurements for the development double perturbations. |
| [panel_input_guideViews.py](panel_input_guideViews.py) | Pair opposite physical guides with separate control halves and repeat after swapping references. |
| [panel_input_markerDesign.py](panel_input_markerDesign.py) | Keep the two shared center programs intact and remove their marker IDs from every hidden outcome. |
| [panel_input_observeView.py](panel_input_observeView.py) | Score native RNA shifts and reconstruct the prior standardized log-on-log residual on unmasked markers. |
| [panel_input_package.py](panel_input_package.py) | Native RNA measurements for cross-panel tests on disjoint cells. |
| [panel_input_pairedPartitions.py](panel_input_pairedPartitions.py) | Score ten disjoint cell allocations, quarter-depth centers and registered physical-order checks. |
| [panel_input_parentScores.py](panel_input_parentScores.py) | Rebuild the full and twenty half-single forecasts, checking all original anchor scores first. |
| [panel_input_reducedCenter.py](panel_input_reducedCenter.py) | Halve each input's treated-cell count again and keep its entire original D-control reference. |
| [panel_input_selectedCells.py](panel_input_selectedCells.py) | Read only the registered training double, control and single-cell rows for the two screens. |
