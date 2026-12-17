# Does training on the opposite half improve a double forecast?

**Same-half training gave the lower average error.** On 104 Norman development pairs, the standardized mean absolute error was **0.4471** for same-half and **0.4665** for opposite-half training. Same-half won on 61 pairs and in three of the five folds. Opposite-half won on 43 pairs and in folds 2 and 3. The gap was largest for G1/S and close to zero for erythroid output. [Run All notebook](../../books/assay_split/assay_split_parentHalfTraining.ipynb) · [Editable figure](../../stats/split_train/split_train_parentTraining.svg)

![Absolute forecast errors by program with paired differences and bootstrap ranges](../../stats/split_train/split_train_parentTraining.png)

| Observed program | Addition | Full-parent ridge | Same half | Opposite half | Same − opposite |
|---|---:|---:|---:|---:|---:|
| G1/S replication | 0.6547 | 0.5947 | 0.5831 | 0.6217 | −0.0386 |
| MHC-I loading | 0.6010 | 0.5013 | 0.4930 | 0.5228 | −0.0297 |
| Glycolytic enzymes | 0.4734 | 0.3435 | 0.3422 | 0.3509 | −0.0087 |
| Erythroid output | 0.3654 | 0.3709 | 0.3700 | 0.3706 | −0.0006 |
| **Mean** | **0.5236** | **0.4526** | **0.4471** | **0.4665** | **−0.0194** |

Each cell reports absolute error divided by that program's single-response RMS. Lower is better. The final column uses unrounded estimates. The same-minus-opposite gap was −0.0194, with a descriptive 95% paired bootstrap range of −0.0368 to −0.0018. Each individual program's range crossed zero. Pairs share parents, and the resampling holds the fitted forecasts fixed. This limits inference beyond this screen. [Errors in standardized and log₂ units](../../stats/split_train/split_train_errors.csv) · [Pair counts, fold results and ranges](../../stats/split_train/split_train_contrasts.csv)

## What changed during training

The two models saw identical parent features from one half of the single-activation cells. To compute the training residual, we subtracted either that half's parent sum or the other half's sum from the measured double. We reversed the halves and pooled ten splits, giving every pair equal weight. Both models used the same full single responses at prediction time. Each program had one prediction per held-out pair. The original 27 test outcomes had no role in this fit. [Protocol](../model_notes/model_notes_halfTrainingProtocol.md) · [All 416 forecasts and observed shifts](../../stats/split_train/split_train_predictions.csv)

The earlier G1/S result concerned how a correction correlated with a residual when the subtraction changed. Reusing noisy parent measurements can inflate that correlation. A separate issue is how well the final forecast predicts the observed double. When a parent sum is unusually high from sampling noise, a negative correction can compensate for the error in that same sum. Opposite-half training removes that particular cue. This is a possible explanation for the direction of the result. The comparison does not identify a molecular mechanism. [Earlier diagnostic](score_notes_parentHalfResiduals.md)

## Checks on the conclusion

- **Matched tuning.** The two arms shared a penalty selected inside each outer training fold. Errors were 0.4597 and 0.4729. The difference of −0.0132 had a paired range of −0.0300 to +0.0042. The direction persisted with less separation. [Training-only selection](../../stats/split_train/split_train_tuning.csv)
- **New parent in the double training set.** We removed every double involving each of 70 parents in turn. Its measured single remained available. After averaging the two holdouts within each pair, the fixed-penalty errors were 0.4508 and 0.4755. Both parents were absent in 23 of the 208 prediction cases, spanning 21 unique pairs. [Holdout forecasts](../../stats/split_train/split_train_parentHoldouts.csv)
- **Panel definitions.** A separate analysis repeats the fixed comparison across 745 overlapping definitions on these same development pairs. [Five-family results](../model_notes/model_notes_registrySensitivity.md)

## Can responses in other programs help?

With full-parent residuals and separate inner tuning, using three features per program gave MAE **0.4645**. Using twelve features from all four programs gave **0.4467**. The three-minus-twelve difference was +0.0178, with a paired range of −0.0041 to +0.0403. The twelve-feature version improved the average under parent exclusion (0.4636 to 0.4487) but lost ground in the small subgroup where both parents disappeared from training. This comparison tests feature breadth separately from the training-half change.

| Across 104 pairs, Spearman ρ | Measured | Three features | Twelve features |
|---|---:|---:|---:|
| G1/S and MHC-I | −0.146 | −0.216 | −0.067 |
| G1/S and glycolysis | +0.354 | +0.360 | +0.381 |
| G1/S and erythroid | −0.024 | +0.040 | −0.033 |
| MHC-I and glycolysis | −0.245 | −0.284 | −0.240 |
| MHC-I and erythroid | −0.202 | −0.338 | −0.311 |
| Glycolysis and erythroid | −0.334 | −0.195 | −0.294 |

The mean absolute discrepancy across the six associations fell from **0.0756 to 0.0448**. Four improved. G1/S with MHC-I and G1/S with glycolysis worsened. Relationship fidelity is a separate outcome from point accuracy. These are associations across measured doubles. [All methods and six program pairs](../../stats/split_train/split_train_relationships.csv)

## Reproduce

Run the notebook on a standard CPU. It embeds four verified input tables and the code, fits the models, draws the figure and creates a downloadable ZIP. It runs independently of Drive or repository access. The command-line equivalent is `PYTHONPATH=src python -m cdse_panel.parent_half_training_cli`. A clean local notebook run reproduced all eight output digests. Regression checks exchange the A/B labels, change an entire held-out fold's outcomes and compare the fixed forecasts to separate v1 ridge fits. [Tests](../../tests/model_tests/model_tests_parentHalfTraining.py) · [Run receipt](../../stats/split_train/split_train_manifest.json) · [Project map](../README.md)
