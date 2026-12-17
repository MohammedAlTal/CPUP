# Analysis entry points and shared utilities

Utilities and entry points used across analysis modules.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Analysis notebooks](../../books/study_tools/README.md)

## Python modules

| File | Description |
| --- | --- |
| [study_tools_assembleReviewDataset.py](study_tools_assembleReviewDataset.py) | Extract the proposed panel counts, validate the marker decisions and publish the review files. |
| [study_tools_entry.py](study_tools_entry.py) | Command-line entry point. |
| [study_tools_expansionReviewCli.py](study_tools_expansionReviewCli.py) | Replay the control-only candidate review and the independent screen inventory. |
| [study_tools_externalActivationInventory.py](study_tools_externalActivationInventory.py) | Count external single-activation labels and map the signed Norman markers to the external gene axis. |
| [study_tools_laneMatchedGeneShifts.py](study_tools_laneMatchedGeneShifts.py) | Compare pooled target CPM with lane-specific S-control CPM weighted by each target's library sizes. |
| [study_tools_measureLockedDoubles.py](study_tools_measureLockedDoubles.py) | Verify the model freeze and measure locked-pair RNA against the frozen T control pool. |
| [study_tools_package.py](study_tools_package.py) | Audit baseline marker coverage for the proposed K562 programs. |
| [study_tools_pairMeasurementTables.py](study_tools_pairMeasurementTables.py) | Convert partition-specific lane totals to marker effects and program responses for every gene pair. |
| [study_tools_parentTrainingErrors.py](study_tools_parentTrainingErrors.py) | Collapse paired losses before comparing arms and resample whole development pairs together. |
| [study_tools_parentTrainingRelationships.py](study_tools_parentTrainingRelationships.py) | Compare all six program rank associations on matched out-of-fold double forecasts. |
| [study_tools_prepareNextStepInputs.py](study_tools_prepareNextStepInputs.py) | Export raw single and S-control marker counts with all-gene library sizes and baseline evidence. |
| [study_tools_prepareReviewCli.py](study_tools_prepareReviewCli.py) | Read the panel and cache options and build the review dataset. |
| [study_tools_programCoResponseTables.py](study_tools_programCoResponseTables.py) | Correlate the measured scores of each pair of programs across the same single activations. |
| [study_tools_readCandidatePrograms.py](study_tools_readCandidatePrograms.py) | Read the six K562 dictionary entries and list their marker genes in source order. |
| [study_tools_responseFigureStyle.py](study_tools_responseFigureStyle.py) | Plot labels, colors and typography shared by the K562 measurement figures. |
| [study_tools_summarizePairTargets.py](study_tools_summarizePairTargets.py) | Count distinct pairs and retained double cells incident to each target in each partition. |
| [study_tools_summarizeProgramCoverage.py](study_tools_summarizeProgramCoverage.py) | Summarize feature coverage, expression thresholds and eligible markers for each program. |
| [study_tools_writeProgramCoResponse.py](study_tools_writeProgramCoResponse.py) | Read the measured single responses and publish their edge values and one plot per scored program. |
