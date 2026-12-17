# Panel expansion audit

Coverage and eligibility checks for the expanded candidate program panels.

[Results and figures](../README.md) · [Repository guide](../../README.md)

## Tables

| File | Description |
| --- | --- |
| [scope_check_candidateControlCoverage.csv](scope_check_candidateControlCoverage.csv) | Candidate control coverage. Fields include `candidate_panel`, `marker`, `lane`, `n_controls`. |
| [scope_check_externalActivationTargets.csv](scope_check_externalActivationTargets.csv) | External activation targets. Fields include `target`, `external_single_cells`, `has_norman_single`. |
| [scope_check_externalMarkerAxis.csv](scope_check_externalMarkerAxis.csv) | External marker axis. Fields include `panel_id`, `marker`, `external_feature_rows`. |
| [scope_check_parentHalfPredictions.csv](scope_check_parentHalfPredictions.csv) | Parent half predictions. Fields include `target_a`, `target_b`, `development_fold`, `panel_id`. |
| [scope_check_parentHalfRotations.csv](scope_check_parentHalfRotations.csv) | Parent half rotations. Fields include `panel_id`, `seed`, `feature_half`, `n_pairs`. |
| [scope_check_parentHalfSummary.csv](scope_check_parentHalfSummary.csv) | Parent half summary. Fields include `panel_id`, `metric`, `n_rotations`, `n_defined`. |

## Figures

| Figure | Formats |
| --- | --- |
| Parent half residuals | [PNG](scope_check_parentHalfResiduals.png) · [SVG](scope_check_parentHalfResiduals.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [scope_check_feasibilityManifest.json](scope_check_feasibilityManifest.json) | Feasibility manifest. Records the inputs, settings or checks saved for this calculation. |
| [scope_check_parentHalfAudit.json](scope_check_parentHalfAudit.json) | Parent half audit. Records the inputs, settings or checks saved for this calculation. |
