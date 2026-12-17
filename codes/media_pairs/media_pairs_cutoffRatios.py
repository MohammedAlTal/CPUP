from ..knockdown_replication.response_direction import response_direction
from ..program_repeatability.review_inputs import MODELS


def cutoff_ratios(measurements, cutoffs):
    """Compare each signed residual with its matched cutoff and retain both directional extremes."""
    scored = response_direction(measurements, cutoffs)
    ratios = [mode + "_ratio" for mode in MODELS]
    for mode, ratio in zip(MODELS, ratios):
        scored[ratio] = scored[mode + "_residual"] / scored[mode + "_cutoff"]
    scored["min_ratio"] = scored[ratios].min(axis=1)
    scored["max_ratio"] = scored[ratios].max(axis=1)
    scored["limiting_above"] = scored[ratios].idxmin(axis=1).str.removesuffix("_ratio")
    scored["limiting_below"] = scored[ratios].idxmax(axis=1).str.removesuffix("_ratio")
    return scored
