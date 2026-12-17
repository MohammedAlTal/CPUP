import numpy as np


DEPARTURE_TOLERANCE = 1e-12


def label_program_errors(forecasts):
    """Label parent signs and signed departures, then measure calibrated and additive errors."""
    frame = forecasts.copy()
    columns = ["parent_a", "parent_b", "observed", "calibrated", "addition", "scale"]
    if not np.isfinite(frame[columns]).all().all() or frame.scale.le(0).any():
        raise ValueError("All shifts, predictions and positive program scales must be finite.")
    a, b = np.sign(frame.parent_a), np.sign(frame.parent_b)
    frame["parent_direction"] = np.select([(a == 0) | (b == 0), a == b], ["zero", "same"], default="opposite")
    frame["departure"] = frame.observed - frame.addition
    frame["double_direction"] = np.select(
        [frame.departure > DEPARTURE_TOLERANCE, frame.departure < -DEPARTURE_TOLERANCE],
        ["above", "below"], default="tied")
    frame["signed_miss"] = frame.observed - frame.calibrated
    frame["calibrated_mae"] = frame.signed_miss.abs()
    frame["addition_mae"] = frame.departure.abs()
    frame["calibration_gain"] = frame.addition_mae - frame.calibrated_mae
    for column in ["observed", "addition", "calibrated", "signed_miss", "departure"]:
        frame[column + "_log2"] = frame[column] * frame.scale
    return frame.sort_values(["role", "pair_id", "program_id"], ignore_index=True)
