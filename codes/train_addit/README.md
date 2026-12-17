# Development-set addition

Evaluate the sum of the single-gene responses on observed Norman development pairs.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/train_addit/README.md)

## Python modules

| File | Description |
| --- | --- |
| [train_addit_developmentAdditionAnalysis.py](train_addit_developmentAdditionAnalysis.py) | Sum the frozen single responses, measure development doubles and publish the baseline comparison. |
| [train_addit_developmentAdditionCli.py](train_addit_developmentAdditionCli.py) | Read input locations and generate the development measurements and additive forecasts. |
| [train_addit_developmentMeasurementTables.py](train_addit_developmentMeasurementTables.py) | Normalize development marker sums against D controls using each pair's lane library weights. |
| [train_addit_evaluateDevelopmentAddition.py](train_addit_evaluateDevelopmentAddition.py) | Match additive predictions to development labels and summarize errors across programs and pairs. |
| [train_addit_measureDevelopmentDoubles.py](train_addit_measureDevelopmentDoubles.py) | Allowlist development pairs and D controls and measure their four primary RNA readouts. |
