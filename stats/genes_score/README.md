# Gene-grouping comparison

Evaluate genuine co-response panels against shuffled memberships.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/genes_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [genes_score_coherenceByDraw.csv](genes_score_coherenceByDraw.csv) | Coherence by draw. Fields include `draw`, `within_panel_pearson_r`. |
| [genes_score_drawScores.csv](genes_score_drawScores.csv) | Draw scores. Fields include `control`, `draw`, `pair_balanced_mae`, `target_balanced_mae`. |
| [genes_score_overall.csv](genes_score_overall.csv) | Overall. Fields include `control`, `weighting`, `biological_mae`, `matched_mean_mae`. |
| [genes_score_programScores.csv](genes_score_programScores.csv) | Program scores. Fields include `control`, `program`, `endpoint_label`, `biological_mae`. |
| [genes_score_targetDeletions.csv](genes_score_targetDeletions.csv) | Target deletions. Fields include `control`, `removed_target`, `n_removed_pairs`, `n_scored_pairs`. |
| [genes_score_targetScores.csv](genes_score_targetScores.csv) | Target scores. Fields include `control`, `held_target`, `n_pairs`, `biological_mae`. |

## Figures

| Figure | Formats |
| --- | --- |
| Norman grouping control | [PNG](genes_score_figuresNormanGroupingControl.png) · [SVG](genes_score_figuresNormanGroupingControl.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [genes_score_coherenceCheck.json](genes_score_coherenceCheck.json) | Coherence check. |
