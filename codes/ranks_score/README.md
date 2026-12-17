# Norman gene-selection comparison

Evaluate the two gene-selection rules under whole-target holdout.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/ranks_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [ranks_score_package.py](ranks_score_package.py) | Compare gene selection rules on paired whole-target forecasts. |
| [ranks_score_plotScreenSelection.py](ranks_score_plotScreenSelection.py) | Show model errors and the paired difference with a common scale for each row. |
| [ranks_score_plotSelection.py](ranks_score_plotSelection.py) | Show the mean error for each gene pool beside the paired error differences. |
| [ranks_score_selectionScores.py](ranks_score_selectionScores.py) | Describe two aligned error vectors and their paired difference. |
| [ranks_score_selectionTables.py](ranks_score_selectionTables.py) | Pair the two forecasts of each double before resampling, then compare the two selectors. |
| [ranks_score_summarizeSelection.py](ranks_score_summarizeSelection.py) | Summarize gene-selection performance on the Norman whole-target development splits. |
| [ranks_score_summarizeWesselsSelection.py](ranks_score_summarizeWesselsSelection.py) | Compare Wessels gene selection on whole-target holdouts with the archived Norman result. |
