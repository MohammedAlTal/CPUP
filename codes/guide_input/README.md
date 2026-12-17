# Reciprocal-guide inputs

Arrange Wessels pair outcomes by guide order for the panel comparison.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/guide_input/README.md)

## Python modules

| File | Description |
| --- | --- |
| [guide_input_fixedTruthViews.py](guide_input_fixedTruthViews.py) | Match input depth and truth cells while varying the physical-guide composition of the measured panels. |
| [guide_input_guideCells.py](guide_input_guideCells.py) | Reconstruct the archived barcode split before reading RNA only from 86 pairs and their D controls. |
| [guide_input_guideRepeatability.py](guide_input_guideRepeatability.py) | Summarize measured-score agreement across paired cell views for the same 86 conditions. |
| [guide_input_guideScoreViews.py](guide_input_guideScoreViews.py) | Score the fixed panels in two mixed halves and both guide/control assignments. |
| [guide_input_measureGuides.py](guide_input_measureGuides.py) | Reconstruct the two frozen Wessels RNA panels on mixed and reciprocal guides for the same 86 pairs. |
| [guide_input_package.py](guide_input_package.py) | Python package initializer. |
| [guide_input_scoreGuideMask.py](guide_input_scoreGuideMask.py) | Pool selected cells by lane and project their reference-adjusted log RNA shifts onto frozen gene weights. |
