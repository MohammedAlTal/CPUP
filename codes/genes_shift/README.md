# Single-perturbation responses

Measure program changes after one gene is perturbed.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/genes_shift/README.md) · [Analysis notebooks](../../books/genes_shift/README.md)

## Python modules

| File | Description |
| --- | --- |
| [genes_shift_addSingleResponses.py](genes_shift_addSingleResponses.py) | Sum the two measured single responses for each eligible pair and derive program scales from singles. |
| [genes_shift_measureSingleResponses.py](genes_shift_measureSingleResponses.py) | Measure single-target and marker shifts, sampling repeatability and four-marker omission sensitivity. |
| [genes_shift_singleResponseAnalysis.py](genes_shift_singleResponseAnalysis.py) | Verify the frozen inputs, measure the single responses and publish the tables and figures. |
| [genes_shift_singleResponseCli.py](genes_shift_singleResponseCli.py) | Read the release and results paths and measure single-activation responses. |
