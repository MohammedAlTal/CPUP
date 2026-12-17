# Wessels gene-selection comparison

Evaluate gene selection for knockdown pairs under whole-target holdout.

[Results and figures](../README.md) · [Repository guide](../../README.md)

## Tables

| File | Description |
| --- | --- |
| [ranks_knock_drawScores.csv](ranks_knock_drawScores.csv) | Draw scores. Fields include `weighting`, `draw`, `variance_mae`, `center_mae`. |
| [ranks_knock_overall.csv](ranks_knock_overall.csv) | Overall. Fields include `weighting`, `n_pairs`, `n_targets`, `n_programs`. |
| [ranks_knock_pairScores.csv](ranks_knock_pairScores.csv) | Pair scores. Fields include `target_a`, `target_b`, `development_fold`, `variance_mae`. |
| [ranks_knock_programScores.csv](ranks_knock_programScores.csv) | Program scores. Fields include `program`, `variance_mae`, `center_mae`, `variance_minus_center`. |
| [ranks_knock_screenComparison.csv](ranks_knock_screenComparison.csv) | Screen comparison. Fields include `screen`, `n_pairs`, `n_targets`, `n_programs`. |
| [ranks_knock_targetDeletions.csv](ranks_knock_targetDeletions.csv) | Target deletions. Fields include `removed_target`, `n_removed_pairs`, `n_scored_pairs`, `variance_mae`. |
| [ranks_knock_targetScores.csv](ranks_knock_targetScores.csv) | Target scores. Fields include `held_target`, `n_pairs`, `variance_mae`, `center_mae`. |

## Figures

| Figure | Formats |
| --- | --- |
| Norman Wessels gene selection | [PDF](ranks_knock_figuresNormanWesselsGeneSelection.pdf) · [PNG](ranks_knock_figuresNormanWesselsGeneSelection.png) |
