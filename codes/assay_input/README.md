# Inputs for rotating measured panels

Hold the marker and cell budgets fixed while rotating the measured panel.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/assay_input/README.md)

## Python modules

| File | Description |
| --- | --- |
| [assay_input_auditAssays.py](assay_input_auditAssays.py) | Check measured panels against source annotations, cell and pair registers; describe score reproducibility. |
| [assay_input_freezeAssays.py](assay_input_freezeAssays.py) | Choose a fixed marker budget using only shared annotations and S-control measurements. |
| [assay_input_measureAssays.py](assay_input_measureAssays.py) | Score the frozen equal-budget panels on the original RNA cell and control partitions. |
| [assay_input_package.py](assay_input_package.py) | Python package initializer. |
