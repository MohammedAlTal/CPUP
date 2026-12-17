# What did the frozen scGPT embedding retain?

Across 105 held-out single-gene targets, the scGPT readout recovered glycolytic and erythroid responses most accurately by rank. PCA ranked the targets slightly closer to measured RNA for each of the four programs. Both representations preserved the signs of all six program relationships. The strength of a relationship could still change considerably. [Six-relationship figure](../../stats/embed_scgpt/embed_scgpt_figuresProgramRelationships.png) · [Run All notebook](../../books/embed_scgpt/embed_scgpt_normanScgpt.ipynb)

**Follow-up.** The [marker removal study](embed_notes_maskingResults.md) compares both readouts under five matched input conditions. A fresh unmasked scGPT run keeps random gene priorities paired across masks. The estimates below describe the original sampling procedure.

## Relationships between programs

| Program pair | Measured RNA ρ | PCA ρ | scGPT ρ |
| --- | ---: | ---: | ---: |
| G1/S replication and MHC-I loading | −0.201 | −0.409 | −0.547 |
| G1/S replication and glycolytic enzymes | +0.424 | +0.571 | +0.639 |
| G1/S replication and erythroid output | −0.024 | −0.050 | −0.148 |
| MHC-I loading and glycolytic enzymes | −0.292 | −0.652 | −0.513 |
| MHC-I loading and erythroid output | −0.126 | −0.015 | −0.025 |
| Glycolytic enzymes and erythroid output | −0.296 | −0.416 | −0.435 |

Each entry is a Spearman correlation across the same 105 targets. For MHC-I and glycolysis, targets that ranked higher for one response tended to rank lower for the other. Both readouts exaggerated that tendency. For G1/S and MHC-I, scGPT produced the largest discrepancy, with a correlation 0.346 more negative than the RNA estimate. Averaged over all six pairs, the absolute difference from measured RNA was 0.162 for PCA and 0.191 for scGPT. These are descriptive comparisons on this cohort. The G1/S–erythroid RNA estimate was near zero, giving little biological weight to its sign. [Relationship estimates and independent RNA halves](../../stats/embed_scgpt/embed_scgpt_programRelationships.csv)

## Recovery of individual programs

| Program | PCA rank ρ | scGPT rank ρ | RNA split-half ρ | PCA shift MAE | scGPT shift MAE |
| --- | ---: | ---: | ---: | ---: | ---: |
| G1/S replication | 0.671 | 0.661 | 0.263 | 0.00916 | 0.00905 |
| MHC-I loading | 0.659 | 0.634 | 0.507 | 0.00758 | 0.00783 |
| Glycolytic enzymes | 0.930 | 0.901 | 0.793 | 0.00928 | 0.01145 |
| Erythroid output | 0.910 | 0.877 | 0.856 | 0.02429 | 0.02950 |

The rank columns compare measured and out-of-fold predicted shifts across targets. Mean absolute error (MAE) measures the size of the shift error in UCell units. G1/S was the only program with a slightly lower MAE for scGPT, and it had the lowest RNA split-half agreement. The two RNA halves use distinct target and reference cells. Both readouts observe the same cells used for the full RNA score, so split-half agreement is a separate measure of within-screen repeatability. Both readouts had lower MAE than predicting zero shift for every target in each program. [Per-program metrics](../../stats/embed_scgpt/embed_scgpt_programMetrics.csv) · [Labeled readout figure](../../stats/embed_scgpt/embed_scgpt_figuresProgramReadout.png) · [All 420 target–program shifts](../../stats/embed_scgpt/embed_scgpt_targetShifts.csv)

## What the comparison establishes

The readouts used the same 6,720 single-activation cells, 500 fitting controls, 500 reference controls, measured scores, lane weights and whole-target folds. The scGPT checkpoint remained frozen. Only feature scaling and the ridge readout were fitted on the training cells. Each outer fold selected ridge strength 10 for scGPT, the largest value in the prespecified grid. PCA selected 0.1 in every fold. The comparison describes these two pipelines as implemented, including their different dimensions (32 PCs and 512 scGPT coordinates) and the scGPT cap of 1,199 expressed-gene tokens per cell. It cannot isolate a pretraining effect. Exposure of the pretrained model to this exact screen is unknown. [Outer fits](../../stats/embed_scgpt/embed_scgpt_outerFits.csv) · [Inference details](embed_notes_scgptInference.md) · [Frozen PCA design](embed_notes_coResponseGraphs.md)

The figures describe how RNA programs **respond together across interventions**. They support a claim about information recovered after observing a perturbed cell. Two programs can respond to the same perturbation without one regulating the other. V1 separately tested whether single-gene measurements could forecast the response to a new double activation before observing it. [V1 test results](../score_notes/score_notes_v1Test.md)

## Reproduce or inspect

The project Mac encoded all 7,720 cells in 323 seconds of inference on its M5 GPU. An independent Run All with only the raw GEO files and public weights already on disk rebuilt the count matrix, encoded all cells again, fitted the readouts and plotted both figures in 5 minutes 57 seconds. All 13 scientific output files, including the embeddings, matched the CLI run byte for byte. Replaying the fits with verified embeddings cached took 5.6 seconds. The archived embeddings have 512 finite, unit-normalized coordinates per barcode. Independent arithmetic from the released per-cell predictions reproduced all 420 scGPT target shifts and all six correlations. Replaying the published coefficients reproduced the cell predictions to within 10⁻¹². [Manifest and output hashes](../../stats/embed_scgpt/embed_scgpt_manifest.json) · [64-cell upstream comparison](../../tests/tests_input/tests_input_scgptUpstreamParity.json) · [Run All notebook](../../books/embed_scgpt/embed_scgpt_normanScgpt.ipynb)

[Draft map](../README.md) · [Project status](../study_notes/README.md)
