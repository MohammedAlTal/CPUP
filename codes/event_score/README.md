# Predicting program departures

Assess precision, recall and event prevalence for departures from addition.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/event_score/README.md) · [Analysis notebooks](../../books/event_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [event_score_evaluateProgramEvents.py](event_score_evaluateProgramEvents.py) | Evaluate held-out departures from addition across the two 32-program development screens. |
| [event_score_fitEventFold.py](event_score_fitEventFold.py) | Fit the regressions and inner-cross-fitted classifiers using the outer training doubles. |
| [event_score_forecastProgramEvents.py](event_score_forecastProgramEvents.py) | Issue untouched pair forecasts, then apply training cutoffs to the held-out RNA responses. |
| [event_score_package.py](event_score_package.py) | Forecast program-level departures from parent-single addition. |
| [event_score_pairedEventContrasts.py](event_score_pairedEventContrasts.py) | Bootstrap whole pairs with all programs together and recompute pooled AP for paired contrasts. |
| [event_score_plotEventRecovery.py](event_score_plotEventRecovery.py) | Draw empirical precision–recall curves, event prevalence and fixed-budget operating points. |
| [event_score_summarizeEventCalls.py](event_score_summarizeEventCalls.py) | Count measured events and correct signed calls at the frozen per-fold inspection budget. |
