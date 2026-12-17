# Analysis acceptance checks

| Test | Expected behavior |
|---|---|
| Tiny count matrix with known row/column order and a gene outside the panel | Per-cell library totals include the outside gene. Streamed marker counts and normalized scores match an independent direct calculation. |
| Construct parsing and barcode ownership | Both guide orders and suffixed versions map to the same ordered key. A single plus a negative guide stays a single. Every retained barcode has one role. S, D and T control sets have empty pairwise intersections. |
| Identical treated and lane-matched reference proportions | Every marker shift and program shift is zero within numerical tolerance, including a marker with zero counts in both groups. |
| Parent order, constant features and identical experts | Swapping A and B preserves predictions. A constant feature, zero variance or zero correction triggers the specified fallback with finite outputs. On noiseless additive toy responses, addition has zero error. |
| Leakage and table alignment | After freezing QC, cohort membership and split keys, withholding all final-test RNA values during training and forecasting leaves coefficients, weights and keyed predictions identical. Shuffling table row order preserves keyed outputs after restoring the saved split. |
| Endpoint roles | Adding or removing an exploratory score or descriptive marker leaves the shared weight, pooling strength and primary MAE unchanged. Every model uses the same approved primary panel IDs. |
| Reproducibility | A fresh core run reproduces the pair counts and manifests exactly. Compare CPU floating-point results at an initial absolute tolerance of 1e-8 on the same software versions and investigate larger differences. Report actual wall time and peak memory from that run. |

The GPU pilot has its own acceptance test. A 64-cell batch must return finite, correctly ordered embeddings before scaling up. If the checkpoint or embedding checks fail, retain the verified expression/PCA result or present the main ensemble on its own.

[Draft map](../README.md) · [Implementation plan for the analysis notebook](usage_notes_analysisWorkflow.md) · [Frozen scGPT inference and fallback](../embed_notes/embed_notes_scgptInference.md)
