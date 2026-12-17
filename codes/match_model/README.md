# Models with random panels

Fit the same model comparisons with matched random gene panels.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/match_model/README.md)

## Python modules

| File | Description |
| --- | --- |
| [match_model_developmentInputs.py](match_model_developmentInputs.py) | Load development reference outcomes and the parent singles needed to reproduce the common-outcome task. |
| [match_model_familyPairLosses.py](match_model_familyPairLosses.py) | Fit all five nested held-out folds and average the standardized error over the 32 anchor programs. |
| [match_model_fitRandomFamilies.py](match_model_fitRandomFamilies.py) | Replay the biological families and refit their matched random controls on development folds. |
| [match_model_package.py](match_model_package.py) | Evaluate size- and control-expression-matched gene families on common held-out RNA outcomes. |
