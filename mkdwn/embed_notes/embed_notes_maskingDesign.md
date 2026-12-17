# Recovering RNA program scores after removing their markers

Can a readout still rank target responses and recover their relationships when the representation never receives the 21 genes that define the four scores? The comparison changes the representation inputs while keeping every RNA score, barcode, control role, target assignment and validation fold fixed. It uses the single-activation experiment only.

## One measured reference

The frozen cohort contains 64 sampled cells for each of 105 single-gene activations, 500 fitting controls and 500 independent reference controls. We retain all 30,880 per-cell UCell scores on the original 29,852-gene background. A target shift averages the difference between each cell's score and the mean of the reference controls from its lane. The readout undergoes the same subtraction, with its own fold's predictions for the reference controls. [UCell](https://pubmed.ncbi.nlm.nih.gov/34285779/) · [Cohort and readout design](embed_notes_coResponseGraphs.md) · [Frozen marker list](../../stats/embed_basis/embed_basis_markerCoverage.csv)

## Five input conditions for each representation

1. **Unmasked.** Use all available genes. Rerun scGPT with the paired sampling rule below so the change in sampling procedure stays out of the masking contrast.
2. **Markers.** Hide all 21 genes together, including four G1/S markers, four MHC-I markers, nine glycolytic enzymes and four erythroid markers.
3. **Three matched random sets.** Hide 21 other genes per set. Use exactly the same sets for PCA and scGPT. Sample without replacement across all three sets.

For each gene, measure mean raw UMI count and fraction of cells with a positive count using only the 500 fitting controls. Add 0.001 to each before taking natural logs. Exclude the primary markers, all 105 perturbed targets, undetected genes and previous matches. In random marker order, choose uniformly from the eight nearest eligible genes by Euclidean distance in those two coordinates. Repeat for three masks with the same seeded generator (4541). These match the amount and frequency of expression. Genes such as MCM3 may participate in related biology. The three sets provide a sensitivity check and are too few to establish a randomization null distribution. [Matching code](../../codes/genes_masks/genes_masks_maskingDesign.py)

## Where the genes disappear

**PCA.** Remove the columns from the raw counts. Recompute each retained library total, scale to 10,000 counts per cell and apply log1p. Refit the 32-component centered PCA using training cells within every inner and outer split. Hidden counts cannot affect the normalization denominator. [PCA implementation](../../codes/genes_masks/genes_masks_maskedPca.py) · [Leakage check](../../tests/model_tests/model_tests_maskedPca.py)

**Frozen scGPT.** The [upstream sampler](https://github.com/bowang-lab/scGPT/blob/cebd6fae655b9c585a4807daa3ac31bb764f06b4/scgpt/data_collator.py#L138-L157) draws from expressed genes by a random permutation. If the number of detected genes changes, using the same seed for a new permutation can change many unrelated slots. Here each barcode has a random priority and a separate tie-breaking draw for every gene on the fixed vocabulary axis. Both are fixed across conditions using seed 4542 and the barcode. This preserves uniform sampling without replacement while pairing the draws.

Remove excluded genes before computing quantile boundaries on the remaining positive counts. Recompute bins with the original 50-boundary rule. Give the first 1,199 eligible genes in priority order a slot, then include the cell token. Every originally sampled gene that survives deletion keeps its relative position. Vacancies go to the next eligible genes if available. Expression bins can still change as the distribution changes. The [token checks](../../codes/genes_masks/genes_masks_maskingTokenAudit.py) verify the retained order, final lengths and absence of excluded genes. The [original pilot](embed_notes_scgptInference.md) used a different random sample, so its unmasked estimates can differ.

Each condition uses freshly encoded 512-dimensional unit vectors from the same verified [checkpoint](https://huggingface.co/wanglab/scGPT-human/tree/a24c237737a40f3720f75abb555489e9fe753be6). The encoder weights stay frozen. The pretraining overlap with Norman remains unknown.

## How to read the estimates

Each outer fit learns from 84 single targets plus fitting controls, then scores 21 held-out targets and the separate reference controls. Three inner target folds choose the ridge penalty among 0.1, 1 and 10. Scaling uses training cells only. The model sees the rest of each perturbed transcriptome, so the task measures recovery after a perturbation has been observed.

- **Program recovery** compares 105 predicted target shifts with the measured shifts for one program. Higher Spearman correlation and lower mean absolute error indicate better agreement. The overall summaries average four separately computed metrics.
- **Relationship recovery** compares the Spearman correlation between two predicted programs with that between the same two measured programs. For each mask, average the absolute difference in correlation over the six program pairs. For the random comparison, average the three resulting errors. Averaging the signed correlations first could let opposite errors cancel.
- **Uncertainty** uses 5,000 paired resamples of the 105 targets (seed 4543). Each draw uses identical target indices across all programs, methods and masks and recomputes ranks with average ties. The reported ranges show the middle 95% of the resulting differences. They condition on the learned readouts, controls, gene sets and sampling priorities. They omit refitting and variation over new masks or screens. Individual edge ranges are descriptive and have no multiplicity adjustment.

The UCell labels use ranks against the full expression background. Retained genes can influence those ranks as well as reflect shared cell state, sequencing depth and co-expression. A positive result supports recovery of an RNA summary in these cells. It cannot establish a directed biological mechanism or prospective double-pair accuracy. [Statistical implementation](../../codes/genes_masks/genes_masks_maskingContrasts.py) · [Biological interpretation](../panel_notes/panel_notes_biologicalScope.md) · [Project map](../README.md)
