# Adaptation with local doubles

Compare transferred, locally trained and additive models as local training data increase.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/local_adapt/README.md)

## Tables

| File | Description |
| --- | --- |
| [local_adapt_contrasts.csv](local_adapt_contrasts.csv) | Contrasts. Fields include `source`, `destination`, `assay`, `budget`. |
| [local_adapt_curves.csv](local_adapt_curves.csv) | Curves. Fields include `source`, `destination`, `assay`, `budget`. |
| [local_adapt_pairErrors.csv.gz](local_adapt_pairErrors.csv.gz) | Pair errors. Fields include `source`, `destination`, `assay`, `outer_fold`. |
| [local_adapt_parentOmission.csv](local_adapt_parentOmission.csv) | Parent omission. Fields include `source`, `destination`, `assay`, `omitted_parent`. |
| [local_adapt_recovery.csv](local_adapt_recovery.csv) | Recovery. Fields include `source`, `destination`, `assay`, `budget`. |
| [local_adapt_samplingOrders.csv.gz](local_adapt_samplingOrders.csv.gz) | Sampling orders. Fields include `source`, `destination`, `outer_fold`, `draw`. |

## Figures

| Figure | Formats |
| --- | --- |
| Learning curve | [PNG](local_adapt_figuresLearningCurve.png) · [SVG](local_adapt_figuresLearningCurve.svg) |
