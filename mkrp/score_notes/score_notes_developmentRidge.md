# Can the parent singles predict departures from addition?

This development checkpoint preceded the [completed v1 test](score_notes_v1Test.md).

The ridge correction reduced standardized mean absolute error from **0.524 to 0.453** in five-fold development cross-validation. Across the 104 gene pairs, 76 had smaller errors with ridge and 28 had larger errors, averaging the four programs equally for each pair. The mean error fell in each fold. All 416 predictions came from models trained without the corresponding pair’s double-activation outcome. [All predictions](../../stats/train_ridge/train_ridge_oofPredictions.csv) · [Pair errors](../../stats/train_ridge/train_ridge_pairErrors.csv) · [Fold results](../../stats/train_ridge/train_ridge_foldMetrics.csv)

## Where the correction helped

| RNA program | Addition MAE (log₂) | Ridge MAE (log₂) | Addition standardized MAE | Ridge standardized MAE | Pairs improved | Correlation of predicted and measured departures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| G1/S replication | 0.121 | 0.110 | 0.655 | 0.595 | 60/104 | 0.367 |
| MHC-I assembly and loading | 0.194 | 0.162 | 0.601 | 0.501 | 61/104 | 0.514 |
| Glycolytic and lactate enzymes | 0.107 | 0.077 | 0.473 | 0.343 | 71/104 | 0.525 |
| Erythroid output | 0.248 | 0.252 | 0.365 | 0.371 | 51/104 | 0.182 |

Each standardized error is the absolute miss divided by that program’s fixed single-response scale. The last column is Pearson’s correlation across pairs between the predicted correction and the measured double shift minus addition. Glycolytic enzymes showed the largest standardized error reduction. Erythroid output had the smallest correlation and a slightly higher MAE under ridge. This leaves a concrete question for the planned blend. Can weights learned on development pairs preserve the gains where ridge helped while limiting corrections where addition was already accurate? [Labeled error figure](../../stats/train_ridge/train_ridge_figuresRidgeErrors.svg) · [Full metrics](../../stats/train_ridge/train_ridge_programMetrics.csv) · [Planned blend](../model_notes/model_notes_mixingWeights.md)

## DUSP9 + SNAI1

For the 158 cells carrying this pair, the two parent singles predicted a G1/S shift of +0.035 log₂ units. The fold 3 model shifted that prediction to −0.084. The measured double shifted −0.687. Ridge captured the direction and about **16.5%** of the −0.722 departure from addition. All four G1/S markers shifted down relative to lane-matched D controls, with PCNA at −0.647, MCM2 at −0.672, MCM7 at −0.861 and E2F1 at −0.567. This case was selected after measuring additive errors and before fitting ridge. Its size makes it illustrative. The aggregate comparison above includes every pair. [Labeled predictions for this pair](../../stats/train_ridge/train_ridge_figuresDusp9Snai1.svg) · [Marker measurements](../../stats/train_addit/train_addit_developmentMarkerEffects.csv)

## What each fit saw

Each model predicted one program in one fold. Folds 1 through 4 each held out 21 pairs and trained on 83. Fold 5 held out 20 and trained on 84. The only pair features were the sum, absolute difference and product of the two parent-single scores for that same program. Scores use a fixed scale derived from 105 eligible single activations. Each fit estimated its feature means, standard deviations, intercept and slopes on its training pairs. The prespecified penalty was 0.1 under mean squared loss and applied to the slopes. The fitted correction was added to the parent sum and converted back to native log₂ units. [Estimator specification](../model_notes/model_notes_predictors.md) · [All 20 fitted models and scaling parameters](../../stats/train_ridge/train_ridge_foldFits.csv)

The folds hold out entire combinations. A parent can appear with another partner in training, and development pairs share D-reference cells. The observed gains describe prediction of new combinations in this screen. The same parent measurements enter both the features and the calculation of the observed departure, so part of the signal can reflect single-response measurement noise. The proposed split-half check addresses this issue. The 27 locked pairs retain their earlier addition-only forecasts. Their measured outcomes remain sealed. [Frozen split](score_notes_pairSplit.md) · [Measurement sensitivity checks](score_notes_sensitivityChecks.md)

## Reproduction

From the repository root, run `PYTHONPATH=src python3 -m cdse_panel.development_ridge_cli` or choose **Run all** in the standalone notebook. Both use the published development comparison, fixed single-response scales and frozen fold assignments. The RNA measurements can also serve as the reference for the later embedding comparison. [Run-all notebook](../../books/model_ridge/model_ridge_fitNormanRidgeFolds.ipynb) · [Provenance and checksums](../../stats/train_ridge/train_ridge_manifest.json) · [Embedding readout design](../embed_notes/embed_notes_scoreTargets.md)

An independent scikit-learn implementation rebuilt the features from the single-response table and checked all 416 predictions using the separate development label table. The largest difference between ridge predictions was below 0.000000000001 log₂ units. A clean local Run all reproduced the five CSV files, four figure files and manifest byte for byte in under two seconds with dependencies installed. To repeat the leakage check, run `PYTHONPATH=src python3 -m unittest discover -s tests`. It changes every outcome in each held-out fold in turn and verifies that the predictions and fitted parameters for that fold stay identical. [Fold-isolation test](../../tests/model_tests/model_tests_ridgeFoldIsolation.py) · [Project map](../README.md)
