# Linear and log-scale addition

Compare the sum of the two single perturbations on linear CPM and log₂ RNA scales.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/shift_scale/README.md)

## Python modules

| File | Description |
| --- | --- |
| [shift_scale_conditionMarkerCpm.py](shift_scale_conditionMarkerCpm.py) | Compute marker CPM for each condition and the same pool's lane-matched controls. |
| [shift_scale_evaluateScaleCheck.py](shift_scale_evaluateScaleCheck.py) | Compare the two additive nulls and identify their shared signed departures in Norman development pairs. |
| [shift_scale_extractMarkerCpm.py](shift_scale_extractMarkerCpm.py) | Verify allowed cell pools, pool marker counts, and save condition-specific control references. |
| [shift_scale_measureScaleForecasts.py](shift_scale_measureScaleForecasts.py) | Compare marker-level addition on linear CPM and log2 RNA with the frozen Norman development data. |
| [shift_scale_package.py](shift_scale_package.py) | Marker-level addition on two RNA scales in the Norman development panel. |
| [shift_scale_persistentEvents.py](shift_scale_persistentEvents.py) | Record event identities, overlap and rank within each direction using the weakest cutoff exceedance. |
| [shift_scale_plotScaleComparison.py](shift_scale_plotScaleComparison.py) | Plot Norman forecast errors and the signed large responses shared across additive rules. |
| [shift_scale_programScaleForecasts.py](shift_scale_programScaleForecasts.py) | Construct both nulls gene by gene and aggregate their matched log and CPM shifts. |
| [shift_scale_scaleDepartures.py](shift_scale_scaleDepartures.py) | Use the other four folds to set a program-specific threshold for each forecast and readout. |
| [shift_scale_scaleErrorTables.py](shift_scale_scaleErrorTables.py) | Compare both physical forecasts in each readout, averaging programs within each pair first. |
