# Checks on departure calls

Verify thresholds, splits and outputs for program-level departure prediction.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/event_check/README.md)

## Python modules

| File | Description |
| --- | --- |
| [event_check_measureEventHalves.py](event_check_measureEventHalves.py) | Rebuild unmasked, unclipped additive residuals for each disjoint cell half. |
| [event_check_nativeDeparture.py](event_check_nativeDeparture.py) | Subtract the two single shifts from each double shift using one disjoint cell allocation. |
| [event_check_package.py](event_check_package.py) | Technical repeatability of held-pair RNA departure labels. |
| [event_check_summarizeEventHalves.py](event_check_summarizeEventHalves.py) | Count signed label repeats and assess the technical resolution of near-addition bands. |
