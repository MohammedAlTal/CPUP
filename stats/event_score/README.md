# Predicting program departures

Assess precision, recall and event prevalence for departures from addition.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/event_score/README.md) · [Analysis notebooks](../../books/event_score/README.md)

## Tables

| File | Description |
| --- | --- |
| [event_score_contrasts.csv](event_score_contrasts.csv) | Contrasts. Fields include `screen`, `model`, `reference`, `metric`. |
| [event_score_foldScores.csv](event_score_foldScores.csv) | Fold scores. Fields include `screen`, `model`, `fold`, `candidates`. |
| [event_score_metrics.csv](event_score_metrics.csv) | Metrics. Fields include `screen`, `model`, `candidates`, `n_pairs`. |
| [event_score_predictions.csv.gz](event_score_predictions.csv.gz) | Predictions. Fields include `screen`, `target_a`, `target_b`, `fold`. |
| [event_score_programScores.csv](event_score_programScores.csv) | Program scores. Fields include `screen`, `model`, `program`, `candidates`. |
| [event_score_targetDeletions.csv](event_score_targetDeletions.csv) | Target deletions. Fields include `screen`, `model`, `omitted_target`, `candidates`. |
| [event_score_thresholds.csv](event_score_thresholds.csv) | Thresholds. Fields include `screen`, `fold`, `program`, `cutoff`. |

## Figures

| Figure | Formats |
| --- | --- |
| Program event recovery | [PDF](event_score_figuresProgramEventRecovery.pdf) · [PNG](event_score_figuresProgramEventRecovery.png) |
