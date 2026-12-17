# Inputs for the five panel families

Marker membership and measured features for the five biological definitions of a program.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/class_input/README.md)

## Python modules

| File | Description |
| --- | --- |
| [class_input_conditionShifts.py](class_input_conditionShifts.py) | Compute a condition's endogenous log2 CPM shift against lane-matched reference CPM. |
| [class_input_controlGenes.py](class_input_controlGenes.py) | Measure detection and abundance in the frozen S-control pools for both screens. |
| [class_input_developmentGenes.py](class_input_developmentGenes.py) | Measure raw gene shifts using whitelisted Norman or Wessels development and reference cells. |
| [class_input_fitControlFactors.py](class_input_fitControlFactors.py) | Find ten nonnegative expression patterns in the most variable genes of these control cells. |
| [class_input_historicalCells.py](class_input_historicalCells.py) | Select the frozen 27 test conditions and T controls by metadata before reading their RNA rows. |
| [class_input_makeMeasurements.py](class_input_makeMeasurements.py) | Publish the filtered five-family panel scores and fixed 32-program reference scores. |
| [class_input_matchControlFactors.py](class_input_matchControlFactors.py) | Match factors across disjoint control halves by cosine and compare their leading genes. |
| [class_input_package.py](class_input_package.py) | Control-filtered family measurements for the shared RNA comparison. |
| [class_input_panelRegister.py](class_input_panelRegister.py) | Apply the two-screen gate to registry rows and remove held-out outcome genes for common-task inputs. |
| [class_input_projectScores.py](class_input_projectScores.py) | Average marker log shifts with frozen weights on the supplied gene and panel axes. |
| [class_input_refitControlNmf.py](class_input_refitControlNmf.py) | Rebuild the two control-NMF panel libraries on frozen S cells and test half-sample stability. |
| [class_input_releaseHistorical.py](class_input_releaseHistorical.py) | Measure Norman historical outcomes once, after validating both frozen prediction releases. |
| [class_input_selectedGeneMatrix.py](class_input_selectedGeneMatrix.py) | Read whitelisted cell rows, retain eligible genes, and count endogenous libraries before filtering. |
