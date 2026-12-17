# Norman–Wessels shared programs

Review the shared manual definitions and their measurable markers across both screens.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/panel_shift/README.md)

## Python modules

| File | Description |
| --- | --- |
| [panel_shift_alignReview.py](panel_shift_alignReview.py) | Apply control-based eligibility to matched manual definitions and make an audit trail. |
| [panel_shift_candidateDefinitions.py](panel_shift_candidateDefinitions.py) | Intersect the two manual dictionaries by exact program and source gene symbol. |
| [panel_shift_controlGeneQc.py](panel_shift_controlGeneQc.py) | Audit pooled S-control detectability and retain the weakest lane for each candidate symbol. |
| [panel_shift_featureAliasAudit.py](panel_shift_featureAliasAudit.py) | Inspect same-Ensembl-ID candidates among unequal source symbols, separately from scoring. |
| [panel_shift_freezeControlEvidence.py](panel_shift_freezeControlEvidence.py) | Measure candidate RNA in S controls and exclude target symbols and their alternative IDs across screens. |
| [panel_shift_freezeSharedPanels.py](panel_shift_freezeSharedPanels.py) | Freeze biologically interpretable Norman–Wessels marker sets using stable IDs and S-control RNA. |
| [panel_shift_geneDecision.py](panel_shift_geneDecision.py) | Classify one shared gene using the two screens' S control measurements. |
| [panel_shift_joinPanelMeasurements.py](panel_shift_joinPanelMeasurements.py) | Join both screens' technical results to the complete biological review table. |
| [panel_shift_manualDictionary.py](panel_shift_manualDictionary.py) | Export the shared membership table from the two screens' manual dictionaries. |
| [panel_shift_markerReviewFigure.py](panel_shift_markerReviewFigure.py) | Plot measured marker eligibility for all shared manual programs. |
| [panel_shift_package.py](panel_shift_package.py) | Python package initializer. |
| [panel_shift_panelOverlap.py](panel_shift_panelOverlap.py) | Describe mathematical overlap in every pair of shared program definitions. |
| [panel_shift_plotComplexVAliases.py](panel_shift_plotComplexVAliases.py) | Plot ATP synthase marker names and measured detection across the two control pools. |
| [panel_shift_plotSharedRepeatability.py](panel_shift_plotSharedRepeatability.py) | Draw one directly labeled readout per reviewed program, ordered by Wessels repeatability. |
| [panel_shift_reviewInputs.py](panel_shift_reviewInputs.py) | Resolve all shared candidates and collect independently auditable input data for each screen. |
| [panel_shift_reviewManualPanels.py](panel_shift_reviewManualPanels.py) | Write eligibility, per-gene exclusions, overlap and input hashes from frozen S-control tables. |
| [panel_shift_scoreSharedPrograms.py](panel_shift_scoreSharedPrograms.py) | Measure the 39 shared manual program definitions in the frozen single-target samples. |
| [panel_shift_scoreSharedScreen.py](panel_shift_scoreSharedScreen.py) | Score full and split-half single-target responses on identical frozen marker lists. |
| [panel_shift_screenSources.py](panel_shift_screenSources.py) | Select the frozen single and S-control identities and resolve the endogenous feature axis. |
| [panel_shift_selectedMarkerCounts.py](panel_shift_selectedMarkerCounts.py) | Read only selected CSR rows and retain candidate counts and each cell's full RNA denominator. |
| [panel_shift_sharedMarkerWeights.py](panel_shift_sharedMarkerWeights.py) | Encode each reviewed program as equal retained-marker weights over the shared candidate symbols. |
| [panel_shift_verifySharedMeasurements.py](panel_shift_verifySharedMeasurements.py) | Recompute both score matrices and split-half correlations using only the committed aggregates. |
| [panel_shift_wesselsFeatureAxis.py](panel_shift_wesselsFeatureAxis.py) | Match the locally audited H5AD against the public first-lane GEO feature annotations. |
| [panel_shift_writeRecords.py](panel_shift_writeRecords.py) | Write one deterministic review table. |
