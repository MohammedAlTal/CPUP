# Cross-screen transfer

Train on one screen and predict on the other for the common hidden programs.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/trans_model/README.md)

## Python modules

| File | Description |
| --- | --- |
| [trans_model_assayBlock.py](trans_model_assayBlock.py) | Give each endpoint six anchor-parent features and only the permitted central double measurements. |
| [trans_model_fitTransfer.py](trans_model_fitTransfer.py) | Freeze unscored opposite-screen forecasts from a source-only measured-panel fit. |
| [trans_model_frozenForecasts.py](trans_model_frozenForecasts.py) | Apply the frozen source feature means, divisors, intercepts, coefficients and ensemble weights. |
| [trans_model_package.py](trans_model_package.py) | Python package initializer. |
| [trans_model_readTransferScreen.py](trans_model_readTransferScreen.py) | Read whitelisted inputs, exposing hidden double RNA only when this screen supplies training labels. |
| [trans_model_sourceParameters.py](trans_model_sourceParameters.py) | Learn all regression coefficients on the source screen and ensemble weights from five source-only held folds. |
| [trans_model_targetIdentities.py](trans_model_targetIdentities.py) | Resolve every source single target to a stable ID using the joint control catalog and four legacy names. |
| [trans_model_transferFeatures.py](trans_model_transferFeatures.py) | Construct symmetric parent features and the two separately measured panels in chosen single-RNA units. |
