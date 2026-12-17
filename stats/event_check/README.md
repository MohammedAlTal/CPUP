# Checks on departure calls

Verify thresholds, splits and outputs for program-level departure prediction.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/event_check/README.md)

## Tables

| File | Description |
| --- | --- |
| [event_check_eventRepeatability.csv](event_check_eventRepeatability.csv) | Event repeatability. Fields include `screen`, `seed`, `n_pair_programs`, `n_full`. |
| [event_check_nearAdditionBands.csv](event_check_nearAdditionBands.csv) | Near addition bands. Fields include `screen`, `seed`, `fold_ratio`, `margin_log2`. |
| [event_check_programTechnicalChecks.csv](event_check_programTechnicalChecks.csv) | Program technical checks. Fields include `screen`, `program`, `n_pairs`, `n_full_event`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [event_check_normanHalves.npz](event_check_normanHalves.npz) | Norman halves. Arrays include `pair_ids`, `programs`, `folds`, `seeds`. |
| [event_check_wesselsHalves.npz](event_check_wesselsHalves.npz) | Wessels halves. Arrays include `pair_ids`, `programs`, `folds`, `seeds`. |
