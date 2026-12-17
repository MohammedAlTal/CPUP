import numpy as np

from ..program_repeatability.review_inputs import CUTOFFS, RESIDUALS


def response_direction(measurements, cutoffs):
    """Label each response after comparing all four signed residuals to other-fold cutoffs."""
    key = ["program_id", "development_fold"]
    result = measurements.merge(cutoffs, how="left", on=key, validate="many_to_one")
    values = result[RESIDUALS].to_numpy()
    limits = result[CUTOFFS].to_numpy()
    if not (np.isfinite(values).all() and np.isfinite(limits).all() and (limits > 0).all()):
        raise ValueError("Every readout requires a finite residual and a positive finite cutoff.")
    result["direction"] = np.select([(values > limits).all(axis=1), (values < -limits).all(axis=1)],
                                    ["above", "below"], default="ordinary")
    return result
