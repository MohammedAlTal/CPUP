# Program registry

Registered program definitions and their supporting metadata.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/panel_atlas/README.md)

## Python modules

| File | Description |
| --- | --- |
| [panel_atlas_panelRegistryCli.py](panel_atlas_panelRegistryCli.py) | Audit all three panel registries and assess Norman marker sets on single activations and S controls. |
| [panel_atlas_panelRegistryCounts.py](panel_atlas_panelRegistryCounts.py) | Restrict verified raw counts to the original singles and S controls and qualify genes by S alone. |
| [panel_atlas_panelRegistryFigure.py](panel_atlas_panelRegistryFigure.py) | Show family quartiles and compare each proposed set with its overlapping manual alternative. |
| [panel_atlas_panelRegistryReference.py](panel_atlas_panelRegistryReference.py) | Compare candidate repeatability with 500 size- and abundance-matched sets per candidate. |
| [panel_atlas_panelRegistryRepeatability.py](panel_atlas_panelRegistryRepeatability.py) | Correlate target ranks between the paired cell halves for each split and marker set. |
| [panel_atlas_panelRegistryScreen.py](panel_atlas_panelRegistryScreen.py) | Screen every Norman marker list on singles and check that primary responses match the original tables. |
| [panel_atlas_panelRegistryShifts.py](panel_atlas_panelRegistryShifts.py) | Pool sparse counts within lanes and apply the v1 score to whole cells and each original cell split. |
| [panel_atlas_panelRegistrySummary.py](panel_atlas_panelRegistrySummary.py) | Check reported marker counts, HTML manual entries, frozen roles and the scope of each validation flag. |
| [panel_atlas_plotRegistryForecasts.py](panel_atlas_plotRegistryForecasts.py) | Show which training arm had lower paired error within each panel family. |
| [panel_atlas_registryDoubleShifts.py](panel_atlas_registryDoubleShifts.py) | Measure lane-matched gene shifts for the frozen development pairs and D controls only. |
| [panel_atlas_registryForecastCli.py](panel_atlas_registryForecastCli.py) | Repeat the fixed half-training comparison across all scorable Norman panel definitions. |
| [panel_atlas_registryForecastErrors.py](panel_atlas_registryForecastErrors.py) | Evaluate the fixed four forecasts for one exploratory program and return pair-level losses. |
| [panel_atlas_registryForecastTable.py](panel_atlas_registryForecastTable.py) | Compute each panel's errors and audit every signed outcome and prediction against the primary run. |
