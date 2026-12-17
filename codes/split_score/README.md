# Whole-target evaluation

Assess predictive gain when the evaluation target is entirely unseen.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/split_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [split_score_holdoutTables.py](split_score_holdoutTables.py) | Average the two target-held predictions per pair and rescore both methods on identical subsets. |
| [split_score_matchedScore.py](split_score_matchedScore.py) | Compare the biological assignment at position zero with the same indexed random assignments. |
| [split_score_package.py](split_score_package.py) | Evaluate Norman ridge forecasts with a complete target held out. |
| [split_score_plotTargetHoldout.py](split_score_plotTargetHoldout.py) | Plot how the biological ridge compares with randomly reassigned genes on held targets. |
| [split_score_reviewTargetHoldout.py](split_score_reviewTargetHoldout.py) | Review whole-target ridge errors for Norman development pairs. |
