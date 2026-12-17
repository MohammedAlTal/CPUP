# Norman gene-selection comparison

Evaluate the two gene-selection rules under whole-target holdout.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/ranks_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [ranks_score_drawScores.csv](ranks_score_drawScores.csv) | Draw scores. Fields include `weighting`, `draw`, `variance_mae`, `center_mae`. |
| [ranks_score_overall.csv](ranks_score_overall.csv) | Overall. Fields include `weighting`, `n_pairs`, `n_targets`, `n_programs`. |
| [ranks_score_pairScores.csv](ranks_score_pairScores.csv) | Pair scores. Fields include `target_a`, `target_b`, `development_fold`, `variance_mae`. |
| [ranks_score_programScores.csv](ranks_score_programScores.csv) | Program scores. Fields include `program`, `variance_mae`, `center_mae`, `variance_minus_center`. |
| [ranks_score_targetDeletions.csv](ranks_score_targetDeletions.csv) | Target deletions. Fields include `removed_target`, `n_removed_pairs`, `n_scored_pairs`, `variance_mae`. |
| [ranks_score_targetScores.csv](ranks_score_targetScores.csv) | Target scores. Fields include `held_target`, `n_pairs`, `variance_mae`, `center_mae`. |

## Figures

| Figure | Formats |
| --- | --- |
| Norman variance selection | [PDF](ranks_score_figuresNormanVarianceSelection.pdf) · [PNG](ranks_score_figuresNormanVarianceSelection.png) |
