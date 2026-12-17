import numpy as np


def family_contrast(errors, bootstrap_weights):
    """Compare biological pair losses in row zero with the matched draws in subsequent rows."""
    biological = errors[0]
    controls = errors[1:]
    random_means = controls.mean(axis=1)
    actual = biological.mean()
    null_mean = random_means.mean()
    pair_gain = controls.mean(axis=0) - biological
    interval = np.quantile(bootstrap_weights @ pair_gain, [.025, .975])
    as_good = np.count_nonzero(random_means <= actual)
    q025, median, q975 = np.quantile(random_means, [.025, .5, .975])
    return {
        "biological_mae": actual, "matched_mean_mae": null_mean,
        "matched_q025": q025, "matched_median": median, "matched_q975": q975,
        "matched_mean_mcse": random_means.std(ddof=1) / np.sqrt(len(random_means)),
        "advantage": pair_gain.mean(), "advantage_pct": 100 * pair_gain.mean() / null_mean,
        "pair_ci_low": interval[0], "pair_ci_high": interval[1],
        "n_pairs_better": np.count_nonzero(pair_gain > 0),
        "n_random_as_good": as_good, "p_one_sided": (as_good + 1) / (len(controls) + 1),
    }
