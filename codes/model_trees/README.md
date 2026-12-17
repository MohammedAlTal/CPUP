# Nonlinear program forecasts

Compare a small nonlinear model with the calibrated additive model.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/model_trees/README.md)

## Python modules

| File | Description |
| --- | --- |
| [model_trees_chooseInnerDepth.py](model_trees_chooseInnerDepth.py) | Predict each inner fold from the other three and choose one depth across all primary programs. |
| [model_trees_compareCallBudgets.py](model_trees_compareCallBudgets.py) | Compare event rankings at the calibrated sum's call count within each held fold and direction. |
| [model_trees_developmentInputs.py](model_trees_developmentInputs.py) | Check the pinned Norman measurements against the archived calibrated-sum comparison. |
| [model_trees_evaluateNormanTree.py](model_trees_evaluateNormanTree.py) | Evaluate held-out Norman tree predictions against the frozen calibrated sum and large-event definition. |
| [model_trees_fitNormanTree.py](model_trees_fitNormanTree.py) | Fit the prespecified nested shallow-tree correction on the frozen Norman development measurements. |
| [model_trees_fitResidualTree.py](model_trees_fitResidualTree.py) | Fit the training sum calibration, then learn its remaining residual with one shallow tree. |
| [model_trees_labelLargeEvents.py](model_trees_labelLargeEvents.py) | Recalculate each held fold's training-only cutoff and label signed departures from raw addition. |
| [model_trees_modelErrors.py](model_trees_modelErrors.py) | Average errors by pair and contrast models using whole-pair bootstrap and parent omissions. |
| [model_trees_nestedPredictions.py](model_trees_nestedPredictions.py) | Hold out each complete pair fold, select depth internally and archive every outer prediction and node. |
| [model_trees_package.py](model_trees_package.py) | Nested small-tree evaluation on the frozen Norman development pairs. |
| [model_trees_plotNonlinearComparison.py](model_trees_plotNonlinearComparison.py) | Compare held-out prediction error and recovery of large departures from addition. |
| [model_trees_signedEventMetrics.py](model_trees_signedEventMetrics.py) | Count correct signed calls and distinguish newly recovered events from ones lost to the tree. |
