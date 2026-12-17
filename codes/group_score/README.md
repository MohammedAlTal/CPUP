# Group recovery estimates

Evaluate transfer recovery across six groups of hidden programs.

[Analysis code](../README.md) · [Repository guide](../../README.md)

## Python modules

| File | Description |
| --- | --- |
| [group_score_groupErrorArrays.py](group_score_groupErrorArrays.py) | Validate the frozen group sizes and align their errors by pair and training draw. |
| [group_score_groupRecovery.py](group_score_groupRecovery.py) | Estimate sustained recovery and joint uncertainty across all group and budget comparisons. |
| [group_score_package.py](group_score_package.py) | Estimate group-specific recovery at fixed local RNA training budgets. |
| [group_score_pairedErrorArrays.py](group_score_pairedErrorArrays.py) | Align endpoints and budgets on identical pairs and draws, then average over each sampling unit separately. |
| [group_score_reviewGroupAdaptation.py](group_score_reviewGroupAdaptation.py) | Summarize recovery of six RNA program groups from local doubles in each direction. |
