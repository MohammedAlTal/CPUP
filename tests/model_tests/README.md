# Model and data-isolation tests

Check numerical behavior, guards against data leakage and analysis outputs.

[Verification](../README.md) · [Repository guide](../../README.md)

## Test modules

| File | Description |
| --- | --- |
| [model_tests_additionScaleEvents.py](model_tests_additionScaleEvents.py) | Checks cutoff excludes entire held fold and ties stay ordinary and persistence requires sign agreement across every selected readout. |
| [model_tests_coresponseAttributionStatistics.py](model_tests_coresponseAttributionStatistics.py) | Checks maximum test counts ties keeps draws aligned and handles constant scores and omission is from both pair positions and contributions sum to pooled gain. |
| [model_tests_crossPanelEdges.py](model_tests_crossPanelEdges.py) | Checks view swap and signs and signed degree weight inventory and turnover. |
| [model_tests_crossPanelFoldIsolation.py](model_tests_crossPanelFoldIsolation.py) | Checks measured and shuffled forecasts ignore hidden outcomes in their own fold. |
| [model_tests_crossPanelGraphSolver.py](model_tests_crossPanelGraphSolver.py) | Checks block elimination matches joint normal equations and direction and isolated program. |
| [model_tests_crossedErrorDirections.py](model_tests_crossedErrorDirections.py) | Checks selection and measurement use disjoint halves. |
| [model_tests_cycleAdaptation.py](model_tests_cycleAdaptation.py) | Checks named program errors match separate least squares fits. |
| [model_tests_cycleAdaptationReview.py](model_tests_cycleAdaptationReview.py) | Checks undefined ratio retains margin and paired uncertainty. |
| [model_tests_cycleMarginContributions.py](model_tests_cycleMarginContributions.py) | Checks countervarying program reduces group uncertainty and no variance has no percentage allocation. |
| [model_tests_departureNetworks.py](model_tests_departureNetworks.py) | Reconstruct network checks independently of the figure and analysis code. |
| [model_tests_ensembleFoldIsolation.py](model_tests_ensembleFoldIsolation.py) | Checks outer outcomes cannot change their weights or forecasts. |
| [model_tests_ensemblePairedEvaluation.py](model_tests_ensemblePairedEvaluation.py) | Checks pair weighting parent removal rank ties and key alignment. |
| [model_tests_errorNetworks.py](model_tests_errorNetworks.py) | Reconstruct the network targets, partitions and validation controls independently. |
| [model_tests_graphGuided.py](model_tests_graphGuided.py) | Checks hidden doubles cannot change weights tuning or forecasts and nested neighbor membership and noise votes. |
| [model_tests_groupAdaptation.py](model_tests_groupAdaptation.py) | Checks group assignment excludes measured anchors and rejects repeated ids and archived group maes against separate scalar fits. |
| [model_tests_groupAdaptationReview.py](model_tests_groupAdaptationReview.py) | Checks joint lower bounds match direct bootstrap and recovery edge cases and matched pairs are aligned across all groups and training draws. |
| [model_tests_groupingControl.py](model_tests_groupingControl.py) | Checks exact gene reuse and shared random order across overlapping folds and duplicate markers are rejected. |
| [model_tests_guidePanelModels.py](model_tests_guidePanelModels.py) | Checks fixed truth and depth are shared across input composition and reciprocal predictions ignore held hidden outcomes. |
| [model_tests_halfCellMeasurement.py](model_tests_halfCellMeasurement.py) | Checks grouped membership reconstructs each lane stratified assignment and half uses frozen full single scales. |
| [model_tests_joungMetadata.py](model_tests_joungMetadata.py) | Checks works without any expression data and metadata reader does not resolve expression links. |
| [model_tests_knockdownNetworkLayout.py](model_tests_knockdownNetworkLayout.py) | Checks straight links are visible and every label is clear. |
| [model_tests_knockdownReplicationEvaluation.py](model_tests_knockdownReplicationEvaluation.py) | Checks leave fold out strict cutoffs and zero rank and signed crosses and split recurrence. |
| [model_tests_localAdaptationModels.py](model_tests_localAdaptationModels.py) | Checks matched fits match scalar augmented least squares and other held labels cannot change an untouched pairs forecast error. |
| [model_tests_localAdaptationReview.py](model_tests_localAdaptationReview.py) | Checks fixed fold counts and budgetwise bounds and sustained crossing uses all larger budgets and matched reference. |
| [model_tests_lockedRnaMeasurement.py](model_tests_lockedRnaMeasurement.py) | Checks freeze gate and lane weighted test references. |
| [model_tests_maskedPca.py](model_tests_maskedPca.py) | Checks removed counts cannot affect projection or library denominator. |
| [model_tests_masking.py](model_tests_masking.py) | Checks hidden counts and detections do not reach tokenizer and random controls are disjoint and use only fit cells. |
| [model_tests_nestedProgramTree.py](model_tests_nestedProgramTree.py) | Checks outer outcomes cannot change their own fits or depth and depth ties and sensitivity isolation. |
| [model_tests_parentHalfResiduals.py](model_tests_parentHalfResiduals.py) | Checks both residual definitions share a heldout correction. |
| [model_tests_parentHalfTraining.py](model_tests_parentHalfTraining.py) | Checks heldout labels are isolated and half labels are exchangeable. |
| [model_tests_partnerRanker.py](model_tests_partnerRanker.py) | Independent checks of the partner-conditioned estimator, using small synthetic profiles. |
| [model_tests_pcaCellSelection.py](model_tests_pcaCellSelection.py) | Checks sampling is stratified disjoint and order invariant. |
| [model_tests_pcaGroupIsolation.py](model_tests_pcaGroupIsolation.py) | Checks outer groups references and training only projection. |
| [model_tests_programErrorDirections.py](model_tests_programErrorDirections.py) | Checks signed definitions with negative and zero predictions and standardized errors get equal pair weight inside each stratum. |
| [model_tests_programEventForecasts.py](model_tests_programEventForecasts.py) | Checks thresholds are training only and parent order is exchangeable and signed recall uses all measured events of that sign. |
| [model_tests_programFeatureAblation.py](model_tests_programFeatureAblation.py) | Checks held outcomes and parent order and only allowed csr row spans are read. |
| [model_tests_programRepeatabilityRanking.py](model_tests_programRepeatabilityRanking.py) | Checks eight strict margins and cutoff isolation and reciprocal denominators include all pair programs. |
| [model_tests_publishedBenchmark.py](model_tests_publishedBenchmark.py) | Checks distance and correlation on deltas and independent augmented least squares. |
| [model_tests_randomFamilyFeatures.py](model_tests_randomFamilyFeatures.py) | Checks bijection reuses the same donor at every membership and integer complement reproduces lane weighted RNA. |
| [model_tests_randomFamilyModels.py](model_tests_randomFamilyModels.py) | Checks replays folds and per pair errors and untouched pair in same held fold ignores other held outcomes. |
| [model_tests_randomFamilyReview.py](model_tests_randomFamilyReview.py) | Checks randomization counts equal controls and pairs stay paired and holm preserves order and ties. |
| [model_tests_repairPairInfluence.py](model_tests_repairPairInfluence.py) | Checks components match exhaustive stratified bootstrap and all omissions and foldwise constant scores have zero variance. |
| [model_tests_retrievalMetrics.py](model_tests_retrievalMetrics.py) | Independent arithmetic and integrity checks for the ranking comparison. |
| [model_tests_retrievalReference.py](model_tests_retrievalReference.py) | Independent checks of the source-defined endpoint, without using the CDSE label or recall code. |
| [model_tests_ridgeFoldIsolation.py](model_tests_ridgeFoldIsolation.py) | Checks changing held out outcomes leaves their predictions and fit unchanged. |
| [model_tests_rotationModels.py](model_tests_rotationModels.py) | Checks held truth cannot change predictions or choice scores and profiled rank one matches direct ridge in its shared direction. |
| [model_tests_scaleForecasts.py](model_tests_scaleForecasts.py) | Checks gene level nulls and floor before program mean and condition reference uses its library by lane. |
| [model_tests_scgptReadout.py](model_tests_scgptReadout.py) | Checks synthetic fold isolation and ridge replay and archived PCA replay compares identical relationships. |
| [model_tests_scgptReference.py](model_tests_scgptReference.py) | Opt-in replay on the first 64 frozen barcodes using the upstream encoder on CPU. |
| [model_tests_scgptTokenization.py](model_tests_scgptTokenization.py) | Checks agrees with pinned scGPT collator for ties and truncation. |
| [model_tests_screenTransferModels.py](model_tests_screenTransferModels.py) | Checks no hidden destination archive values needed and source oof replays within screen folds. |
| [model_tests_selectionControl.py](model_tests_selectionControl.py) | Checks population variance and stable id ties with held single excluded and shared priorities reproduce means and prior shuffle for any marker order. |
| [model_tests_selectionReview.py](model_tests_selectionReview.py) | Checks contexts are averaged before pair bootstrap and incident pair deletion. |
| [model_tests_sharedManualDefinitions.py](model_tests_sharedManualDefinitions.py) | Check the eligibility boundary and prevent outcome metrics from changing candidate selection. |
| [model_tests_sharedPanelFreeze.py](model_tests_sharedPanelFreeze.py) | Checks release matches registered membership and control evidence. |
| [model_tests_sharedScoreMatrices.py](model_tests_sharedScoreMatrices.py) | Checks row selection endogenous denominator and control only gate and committed scores and split ranks. |
| [model_tests_sherlockReplay.py](model_tests_sherlockReplay.py) | Checks frozen endpoint and query isolation. |
| [model_tests_targetHoldoutPanels.py](model_tests_targetHoldoutPanels.py) | Checks hidden single changes only its own inference features. |
| [model_tests_treeEventRecovery.py](model_tests_treeEventRecovery.py) | Checks cutoff excludes held outcome and requires strict signed exceedance. |
| [model_tests_v1FreezeReplay.py](model_tests_v1FreezeReplay.py) | Checks reuse archives and reject changed forecasts before raw access. |
| [model_tests_varianceMeasurements.py](model_tests_varianceMeasurements.py) | Checks shared control draws and condition isolation. |
| [model_tests_varianceModel.py](model_tests_varianceModel.py) | Checks realized depth outcomes and resamples are isolated and distribution scores in native and standardized units. |
| [model_tests_wesselsReplication.py](model_tests_wesselsReplication.py) | Checks freeze and heldout parents and heldout outcomes do not change predictions. |
| [model_tests_wholeTargetReview.py](model_tests_wholeTargetReview.py) | Checks pair and target weights and two sided case deletion and tied random score counts as good. |
| [model_tests_wholeTargetRidge.py](model_tests_wholeTargetRidge.py) | Checks matches independent ridge for every program and assignment and held single only changes predictions that use it. |
