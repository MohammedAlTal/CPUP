# Contributions to co-response gain

Identify which Norman programs and perturbation targets contribute to the co-response result.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/joint_trace/README.md)

## Tables

| File | Description |
| --- | --- |
| [joint_trace_overall.csv](joint_trace_overall.csv) | Overall. Fields include `biological_mae`, `matched_mean_mae`, `matched_q025`, `matched_median`. |
| [joint_trace_programGains.csv](joint_trace_programGains.csv) | Program gains. Fields include `rank`, `program`, `endpoint_label`, `biological_mae`. |
| [joint_trace_programTargetOmissions.csv.gz](joint_trace_programTargetOmissions.csv.gz) | Program target omissions. Fields include `omitted_target`, `n_removed`, `n_remaining`, `n_draws`. |
| [joint_trace_targetOmissions.csv](joint_trace_targetOmissions.csv) | Target omissions. Fields include `omitted_target`, `n_removed`, `n_remaining`, `n_draws`. |

## Figures

| Figure | Formats |
| --- | --- |
| Norman coresponse attribution | [PNG](joint_trace_figuresNormanCoresponseAttribution.png) · [SVG](joint_trace_figuresNormanCoresponseAttribution.svg) |
