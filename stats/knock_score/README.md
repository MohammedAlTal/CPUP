# Wessels replication

Assess shared program responses under RNA knockdown in THP-1 cells.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/knock_score/README.md) · [Analysis notebooks](../../books/knock_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [knock_score_allPairLosses.csv](knock_score_allPairLosses.csv) | All pair losses. Fields include `target_a`, `target_b`, `zero`, `addition`. |
| [knock_score_arrayAgreement.csv](knock_score_arrayAgreement.csv) | Array agreement. Fields include `panel_id`, `pairs`, `spearman`, `mean_absolute_difference`. |
| [knock_score_arrays.csv](knock_score_arrays.csv) | Arrays. Fields include `condition`, `array_1_n`, `array_2_n`, `used`. |
| [knock_score_comparisons.csv](knock_score_comparisons.csv) | Comparisons. Fields include `scenario`, `first`, `second`, `difference`. |
| [knock_score_contrasts.csv](knock_score_contrasts.csv) | Contrasts. Fields include `scope`, `panel_id`, `n_pairs`, `first`. |
| [knock_score_edgeContrasts.csv](knock_score_edgeContrasts.csv) | Edge contrasts. Fields include `first`, `second`, `program_a`, `program_b`. |
| [knock_score_ensemble.csv](knock_score_ensemble.csv) | Ensemble. Fields include `target_a`, `target_b`, `panel_id`, `single_a_score`. |
| [knock_score_errors.csv](knock_score_errors.csv) | Errors. Fields include `scope`, `panel_id`, `n_pairs`, `model`. |
| [knock_score_metrics.csv](knock_score_metrics.csv) | Metrics. Fields include `panel_id`, `model`, `mae`, `scenario`. |
| [knock_score_neighbors.csv](knock_score_neighbors.csv) | Neighbors. Fields include `panel_id`, `candidate`, `neighbor`, `training_pairs`. |
| [knock_score_pairLosses.csv](knock_score_pairLosses.csv) | Pair losses. Fields include `target_a`, `target_b`, `addition`, `own`. |
| [knock_score_parentHoldouts.csv](knock_score_parentHoldouts.csv) | Parent holdouts. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [knock_score_predictions.csv](knock_score_predictions.csv) | Predictions. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [knock_score_randomMaps.csv](knock_score_randomMaps.csv) | Random maps. Fields include `g1s_replication`, `glycolytic_enzymes`, `myeloid_phagocyte_signature`, `cytosolic_ribosomal_proteins`. |
| [knock_score_relationships.csv](knock_score_relationships.csv) | Relationships. Fields include `model`, `program_a`, `program_b`, `n_pairs`. |
| [knock_score_ridgeFits.csv](knock_score_ridgeFits.csv) | Ridge fits. Fields include `outer_fold`, `panel_id`, `n_train_pairs`, `scale`. |
| [knock_score_tuning.csv](knock_score_tuning.csv) | Tuning. Fields include `holdout`, `panel_id`, `model`, `penalty`. |
| [knock_score_varianceFolds.csv](knock_score_varianceFolds.csv) | Variance folds. Fields include `panel_id`, `development_fold`, `training_pairs`, `fixed_variance`. |
| [knock_score_variancePlannedDepth.csv](knock_score_variancePlannedDepth.csv) | Variance planned depth. Fields include `planned_cells`, `nll`, `coverage_90`, `width_90`. |
| [knock_score_variancePointBaselines.csv](knock_score_variancePointBaselines.csv) | Variance point baselines. Fields include `model`, `mae`, `rmse`. |
| [knock_score_variancePredictions.csv](knock_score_variancePredictions.csv) | Variance predictions. Fields include `target_a`, `target_b`, `panel_id`, `development_fold`. |
| [knock_score_varianceScores.csv](knock_score_varianceScores.csv) | Variance scores. Fields include `target_a`, `target_b`, `panel_id`, `development_fold`. |
| [knock_score_varianceSummary.csv](knock_score_varianceSummary.csv) | Variance summary. Fields include `scope`, `group`, `model`, `pairs`. |
| [knock_score_varianceTrainingWeights.csv](knock_score_varianceTrainingWeights.csv) | Variance training weights. Fields include `target_a`, `target_b`, `panel_id`, `outer_fold`. |
| [knock_score_weights.csv](knock_score_weights.csv) | Weights. Fields include `outer_fold`, `panel_id`, `calibration_slope`, `n_train_pairs`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [knock_score_manifest.json](knock_score_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
