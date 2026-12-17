# Manuscript evidence checks

Trace numerical report claims to saved analysis outputs.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/study_check/README.md)

## Python modules

| File | Description |
| --- | --- |
| [study_check_checkReplayTables.py](study_check_checkReplayTables.py) | Check every field and row in each regenerated table at the archived export precision. |
| [study_check_package.py](study_check_package.py) | Reproduce the main manuscript figures from the released screen measurements. |
| [study_check_recordInputReads.py](study_check_recordInputReads.py) | Record data and reference files actually opened by the replay in the selected checkout. |
| [study_check_replayCrossPanel.py](study_check_replayCrossPanel.py) | Reconstruct the primary cross-panel forecasts and evaluate archived predictions for both screens. |
| [study_check_replayEnvironment.py](study_check_replayEnvironment.py) | Describe and fingerprint the scientific runtime without machine-specific file paths. |
| [study_check_replayEvents.py](study_check_replayEvents.py) | Refit the three event predictors using the frozen pair folds and training-only thresholds. |
| [study_check_replayHistorical.py](study_check_replayHistorical.py) | Reaggregate the 27 historical pair errors and redraw the forecast figure. |
| [study_check_replayManuscript.py](study_check_replayManuscript.py) | Rebuild the registered manuscript figures and record evidence from a clean checkout. |
| [study_check_replayMediator.py](study_check_replayMediator.py) | Rebuild contributions and omissions from the Wessels marker and expression measurements. |
| [study_check_replayPublished.py](study_check_replayPublished.py) | Regroup the published-split task records and check the five reported SHERLOCK scores. |
| [study_check_replaySelection.py](study_check_replaySelection.py) | Refit both selection rules and the 499 matched partitions on each screen's whole-target splits. |
| [study_check_verifySubmissionFiles.py](study_check_verifySubmissionFiles.py) | Verify every indexed submission file and identify the manifest used in place of Git. |
