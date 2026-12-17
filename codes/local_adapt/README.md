# Adaptation with local doubles

Compare transferred, locally trained and additive models as local training data increase.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/local_adapt/README.md)

## Python modules

| File | Description |
| --- | --- |
| [local_adapt_adaptationInputs.py](local_adapt_adaptationInputs.py) | Yield the fixed destination data, cell views, and matched training draws for each transferred assay. |
| [local_adapt_assayCurve.py](local_adapt_assayCurve.py) | Score nested local calibration sets on identical outer-fold pairs, averaging both cell views and the supplied programs. |
| [local_adapt_budgetPredictions.py](local_adapt_budgetPredictions.py) | Fit separate residual ridges for both anchors using only the named calibration pairs' outcomes. |
| [local_adapt_budgets.py](local_adapt_budgets.py) | Local double-perturbation training budgets in evaluation order. |
| [local_adapt_calibrationOrders.py](local_adapt_calibrationOrders.py) | Shuffle eligible pair IDs once per draw so all budgets are nested inside each fixed training fold. |
| [local_adapt_fitAdaptation.py](local_adapt_fitAdaptation.py) | Predict fixed held-out doubles after calibrating either a transferred forecast or addition on local pairs. |
| [local_adapt_frozenTransfer.py](local_adapt_frozenTransfer.py) | Align a previously frozen source ensemble with both input halves and the registered destination pairs. |
| [local_adapt_localReference.py](local_adapt_localReference.py) | Recover the archived local five-fold ensemble scores and verify both views against their RNA labels. |
| [local_adapt_package.py](local_adapt_package.py) | Measure cross-screen prediction error as local calibration pairs become available. |
