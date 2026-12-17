# Mediator marker follow-up

Trace stable Wessels Mediator responses to their constituent markers.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/media_trace/README.md)

## Tables

| File | Description |
| --- | --- |
| [media_trace_eventSummary.csv](media_trace_eventSummary.csv) | Event summary. Fields include `pair_id`, `program_id`, `direction`, `views_passing_of_four`. |
| [media_trace_markerContributions.csv](media_trace_markerContributions.csv) | Marker contributions. Fields include `stable_gene_id`, `wessels_symbol`, `weight`, `pair_id`. |
| [media_trace_markerDrivers.csv](media_trace_markerDrivers.csv) | Marker drivers. Fields include `pair_id`, `program_id`, `marker_rank`, `stable_gene_id`. |
| [media_trace_markerOmissions.csv](media_trace_markerOmissions.csv) | Marker omissions. Fields include `pair_id`, `program_id`, `assignment`, `guide_order`. |
| [media_trace_orderSummary.csv](media_trace_orderSummary.csv) | Order summary. Fields include `pair_id`, `program_id`, `full_direction`, `assignment`. |
| [media_trace_programViews.csv](media_trace_programViews.csv) | Program views. Fields include `pair_id`, `program_id`, `full_direction`, `assignment`. |
| [media_trace_readoutLeaders.csv](media_trace_readoutLeaders.csv) | Readout leaders. Fields include `pair_id`, `program_id`, `rule`, `readout`. |

## Figures

| Figure | Formats |
| --- | --- |
| Guide order markers | [PNG](media_trace_figuresGuideOrderMarkers.png) · [SVG](media_trace_figuresGuideOrderMarkers.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [media_trace_attributionManifest.json](media_trace_attributionManifest.json) | Attribution manifest. Records the inputs, settings or checks saved for this calculation. |
| [media_trace_markerMeasurementManifest.json](media_trace_markerMeasurementManifest.json) | Marker measurement manifest. Records the inputs, settings or checks saved for this calculation. |
