# Whole-target evaluation

Assess predictive gain when the evaluation target is entirely unseen.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/split_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [split_score_bridge.csv](split_score_bridge.csv) | Bridge. Fields include `weighting`, `biological_mae`, `matched_mean_mae`, `matched_q025`. |
| [split_score_drawScores.csv](split_score_drawScores.csv) | Draw scores. Fields include `draw`, `pair_balanced_mae`, `target_balanced_mae`, `pair_holdout_bridge_mae`. |
| [split_score_overall.csv](split_score_overall.csv) | Overall. Fields include `weighting`, `biological_mae`, `matched_mean_mae`, `matched_q025`. |
| [split_score_programScores.csv](split_score_programScores.csv) | Program scores. Fields include `program`, `endpoint_label`, `biological_mae`, `matched_mean_mae`. |
| [split_score_targetDeletions.csv](split_score_targetDeletions.csv) | Target deletions. Fields include `removed_target`, `n_removed_pairs`, `n_scored_pairs`, `biological_mae`. |
| [split_score_targetScores.csv](split_score_targetScores.csv) | Target scores. Fields include `held_target`, `n_pairs`, `biological_mae`, `matched_mean_mae`. |

## Figures

| Figure | Formats |
| --- | --- |
| Norman whole target ridge | [PNG](split_score_figuresNormanWholeTargetRidge.png) · [SVG](split_score_figuresNormanWholeTargetRidge.svg) |
