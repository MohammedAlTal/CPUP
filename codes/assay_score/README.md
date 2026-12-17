# Comparison of measured panels

Identify which panel predicts each hidden program group most effectively.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/assay_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [assay_score_groupLosses.py](assay_score_groupLosses.py) | Collapse physical orientations and pool program errors within each gene pair and biological group. |
| [assay_score_package.py](assay_score_package.py) | Python package initializer. |
| [assay_score_panelComparisons.py](assay_score_panelComparisons.py) | Compare fixed assays with multiplicity-aware rank intervals and score training-selected assays on held pairs. |
| [assay_score_reviewRotation.py](assay_score_reviewRotation.py) | Review rotated assays on the two frozen development screens. |
| [assay_score_sensitivityGains.py](assay_score_sensitivityGains.py) | Score candidate-specific parent controls and rank-limited models on identical pairs. |
| [assay_score_validateRotation.py](assay_score_validateRotation.py) | Match every forecast to the registered pairs, cell views, hidden RNA, scales and historical baseline. |
