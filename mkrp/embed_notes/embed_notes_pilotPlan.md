# Recovering program relationships from single cells

Can a compressed representation of a K562 cell recover the four RNA program scores and the six relationships between them across single-gene activations? The design compares measured RNA with two readouts on the same cells, one from PCA and one from a frozen scGPT model. This experiment uses the 105 measured single-gene activations and their S controls. V1’s 27 double-activation test pairs have already been evaluated; any revised double-activation forecaster will need a fresh validation set. [V1 relationship results](../score_notes/score_notes_v1Relationships.md)

## First deliverable

The [completed CPU pilot](embed_notes_rnaPcaResults.md) includes all six relationships, all four program readouts, the frozen cell and fold assignments, and a [Run All notebook](../../books/embed_basis/embed_basis_normanRnaPca.ipynb).

Build one reproducible, CPU-based Run All notebook that prepares a barcode-matched expression dataset, fits the PCA readout and plots its results. The raw Norman count matrix supplies the full gene background needed to rank marker expression within each cell.

1. **Freeze the inputs.** Sample up to 64 cells per single target plus 1,000 S controls, stratified by lane with seed 4483. Split controls into fitting and reference groups within lane and construct. Save the barcodes, the five target-level folds (seed 4484), the common gene vocabulary and the coverage of all 21 markers. These inputs are shared by RNA, PCA and scGPT. [Sampling and scoring](embed_notes_scoreTargets.md)
2. **Measure and predict the same scores.** Compute four per-cell UCell scores on the common gene background. Fit a 32-component PCA and ridge readouts on training targets and fitting controls. Select ridge strength inside the training folds, then predict the cells of each held-out target. Use the same lane-matched reference controls for measured and predicted shifts. The RNA reference here is a shift in mean per-cell rank score; v1 used a shift in pooled marker expression. [Fold and readout design](embed_notes_coResponseGraphs.md)
3. **Report every relationship.** Deliver a 105-target table of measured and out-of-fold predicted shifts, per-program errors and rank correlations, split-half repeatability of the measured shifts, and one figure comparing all six measured and predicted correlations. Flag missing markers, missing lane references and undefined correlations. Chunni can review whether each program’s measurement is repeatable enough to interpret its relationships.

## Frozen scGPT comparison

The completed comparison uses the pinned scGPT checkpoint. Verification on 64 real cells preceded inference on the full matched cohort. The same folds, score targets and control contrasts support both readouts. The experiment measures which relationships can be recovered after observing perturbed cells. [Results](embed_notes_scgptResults.md) · [Checkpoint and inference checks](embed_notes_scgptInference.md)
