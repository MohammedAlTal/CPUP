# Reciprocal-guide comparison

Compare predictions across guide orders and mixed-guide cells.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/guide_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [guide_score_package.py](guide_score_package.py) | Python package initializer. |
| [guide_score_pairGuideLosses.py](guide_score_pairGuideLosses.py) | Average standardized errors within programs and cell views, retaining physical-direction information. |
| [guide_score_pairedGuideSummary.py](guide_score_pairedGuideSummary.py) | Estimate both panel gains and their design interaction by resampling the same whole pairs. |
| [guide_score_plotGuidePanels.py](guide_score_plotGuidePanels.py) | Draw matched panel and direct assay comparisons across Wessels guide arrangements. |
| [guide_score_reviewGuidePanels.py](guide_score_reviewGuidePanels.py) | Compare the E2F and original panels under matched mixed and reciprocal Wessels guide orders. |
| [guide_score_validateGuideForecasts.py](guide_score_validateGuideForecasts.py) | Check that each comparison uses the same registered pair folds, RNA truth and matched counting units. |
