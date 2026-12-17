# Errors by response direction

Locate errors by the directions of the parent responses and the observed departure from addition.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/error_signs/README.md)

## Tables

| File | Description |
| --- | --- |
| [error_signs_directionContrasts.csv](error_signs_directionContrasts.csv) | Direction contrasts. Fields include `role`, `left_parent_direction`, `left_double_direction`, `right_parent_direction`. |
| [error_signs_errorStrata.csv](error_signs_errorStrata.csv) | Error strata. Fields include `role`, `parent_direction`, `double_direction`, `n_pairs`. |
| [error_signs_pairProgramErrors.csv](error_signs_pairProgramErrors.csv) | Pair program errors. Fields include `pair_id`, `program_id`, `target_a`, `target_b`. |
| [error_signs_parentOmission.csv](error_signs_parentOmission.csv) | Parent omission. Fields include `role`, `left_parent_direction`, `left_double_direction`, `right_parent_direction`. |
| [error_signs_robustnessHalfScores.csv](error_signs_robustnessHalfScores.csv) | Half scores. Fields include `pair_id`, `program_id`, `endpoint_label`, `role`. |
| [error_signs_robustnessSignedEventRecovery.csv](error_signs_robustnessSignedEventRecovery.csv) | Signed event recovery. Fields include `role`, `event_direction`, `n_pair_programs`, `n_observed`. |
| [error_signs_robustnessStrataChecks.csv](error_signs_robustnessStrataChecks.csv) | Strata checks. Fields include `check`, `role`, `select_cells`, `evaluate_cells`. |
| [error_signs_robustnessThresholds.csv](error_signs_robustnessThresholds.csv) | Thresholds. Fields include `program_id`, `held_fold`, `single_noise_scale`, `large_departure_cutoff`. |

## Figures

| Figure | Formats |
| --- | --- |
| Direction errors | [PNG](error_signs_figuresDirectionErrors.png) · [SVG](error_signs_figuresDirectionErrors.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [error_signs_directionManifest.json](error_signs_directionManifest.json) | Direction manifest. Records the inputs, settings or checks saved for this calculation. |
| [error_signs_robustnessManifest.json](error_signs_robustnessManifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
