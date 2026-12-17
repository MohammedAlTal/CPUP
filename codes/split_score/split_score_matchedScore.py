import numpy as np


def matched_score(draw_errors):
    """Compare the biological assignment at position zero with the same indexed random assignments."""
    draws = np.asarray(draw_errors, dtype=float)
    if draws.ndim != 1 or not np.isfinite(draws).all() or (draws < 0).any() or len(draws) < 2:
        raise ValueError("Expected one biological error followed by finite matched random errors.")
    biological = draws[0]
    random = draws[1:]
    mean = random.mean()
    gain = mean - biological
    lower, median, upper = np.quantile(random, [.025, .50, .975])
    as_good = int(np.sum(random <= biological))
    return {
        "biological_mae": biological, "matched_mean_mae": mean,
        "matched_q025": lower, "matched_median": median, "matched_q975": upper,
        "gain": gain, "gain_pct": 100 * gain / mean if mean > 0 else np.nan,
        "n_random_as_good": as_good, "p_one_sided": (1 + as_good) / len(draws), "n_random": len(random),
    }
