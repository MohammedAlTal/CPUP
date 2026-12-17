# Measurement-error-aware networks

Compare residual networks with and without adjustment for measurement error.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/noise_model/README.md) · [Analysis notebooks](../../books/noise_model/README.md)

## Tables

| File | Description |
| --- | --- |
| [noise_model_allocations.csv](noise_model_allocations.csv) | Allocations. Fields include `setting`, `seed`, `method`, `mse`. |
| [noise_model_edges.csv](noise_model_edges.csv) | Edges. Fields include `setting`, `program_a`, `program_b`, `single`. |
| [noise_model_fullNorman.csv](noise_model_fullNorman.csv) | Full Norman. Fields include `panel_a`, `panel_b`, `rho`, `mean_split_estimate`. |
| [noise_model_fullWessels.csv](noise_model_fullWessels.csv) | Full Wessels. Fields include `program_a`, `program_b`, `single`, `within`. |
| [noise_model_modes.csv](noise_model_modes.csv) | Modes. Fields include `setting`, `seed`, `side`, `mode`. |
| [noise_model_omissions.csv](noise_model_omissions.csv) | Omissions. Fields include `single`, `within`, `pooled`, `scalar`. |
| [noise_model_simulation.csv](noise_model_simulation.csv) | Simulation. Fields include `setting`, `draw`, `method`, `mse`. |
| [noise_model_subtraction.csv](noise_model_subtraction.csv) | Subtraction. Fields include `program`, `doubles`, `singles`, `reuse_first`. |
| [noise_model_summary.csv](noise_model_summary.csv) | Summary. Fields include `method`, `mse`, `within_mse`, `rank_agreement`. |

## Figures

| Figure | Formats |
| --- | --- |
| Accuracy | [PNG](noise_model_figuresAccuracy.png) · [SVG](noise_model_figuresAccuracy.svg) |
| Norman | [PNG](noise_model_figuresNorman.png) · [SVG](noise_model_figuresNorman.svg) |
| Subtraction | [PNG](noise_model_figuresSubtraction.png) · [SVG](noise_model_figuresSubtraction.svg) |
| Wessels | [PNG](noise_model_figuresWessels.png) · [SVG](noise_model_figuresWessels.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [noise_model_figuresManifest.json](noise_model_figuresManifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
| [noise_model_manifest.json](noise_model_manifest.json) | Manifest. Records the inputs, settings or checks saved for this calculation. |
