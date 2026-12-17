# Shared-program definitions

Cross-screen names, marker lists and eligibility decisions for the shared programs.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/panel_specs/README.md) · [Analysis notebooks](../../books/panel_specs/README.md)

## Python modules

| File | Description |
| --- | --- |
| [panel_specs_auditNormanPanel.py](panel_specs_auditNormanPanel.py) | Read the selected markers, stream the GEO counts, and report coverage in the S controls. |
| [panel_specs_buildMarkerReview.py](panel_specs_buildMarkerReview.py) | Count marker UMIs and positive cells in S, then apply the three marker rules. |
| [panel_specs_markerDispositions.py](panel_specs_markerDispositions.py) | Validate panel membership against baseline measurements and explain every candidate's role. |
| [panel_specs_markerOmissionTables.py](panel_specs_markerOmissionTables.py) | Omit each marker from each four-marker primary score and summarize its effect on direction and ranking. |
| [panel_specs_panelCoverageCli.py](panel_specs_panelCoverageCli.py) | Read command options and write the Norman marker review to the selected directory. |
| [panel_specs_panelResponseTable.py](panel_specs_panelResponseTable.py) | Average the marker shifts for each scored panel and attach target sample sizes. |
| [panel_specs_replicationAtlas.py](panel_specs_replicationAtlas.py) | Render the main comparisons to a separate atlas with editable labels and input hashes. |
| [panel_specs_selectedMarkerUmis.py](panel_specs_selectedMarkerUmis.py) | Filter matrix entries by allowed barcode before summing requested markers into condition-lane groups. |
| [panel_specs_writeDescriptivePanelViews.py](panel_specs_writeDescriptivePanelViews.py) | Write the signed marker correlations and a separate annotated plot for each descriptive set. |
| [panel_specs_writePanelReview.py](panel_specs_writePanelReview.py) | Write the two CSV tables and their Markdown report after rendering the complete review. |
