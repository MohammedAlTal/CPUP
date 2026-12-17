import numpy as np


def loss_summary(pair_rows):
    """Report equal-pair errors and a paired percentile interval after averaging each pair's orientations."""
    rows = pair_rows.sort_index()
    rng = np.random.default_rng(4480)
    n = len(rows)
    counts = rng.multinomial(n, np.full(n, 1/n), size=4000)
    outputs = []
    for model in ("ridge", "ensemble"):
        base = rows[f"{model}_singles"].to_numpy()
        measured = rows[f"{model}_measured"].to_numpy()
        shuffled = rows[f"{model}_shuffled"].to_numpy()
        gain = base - measured
        low, high = np.percentile((counts @ gain) / n, [2.5, 97.5])
        shuffle_lo, shuffle_hi = np.percentile((counts @ (shuffled - measured)) / n, [2.5, 97.5])
        outputs.append(dict(model=model, n_pairs=n, singles_mae=base.mean(), measured_mae=measured.mean(),
                            absolute_gain=gain.mean(), percent_gain=100*gain.mean()/base.mean(),
                            ci_low=low, ci_high=high, n_pairs_improved=int((gain > 0).sum()),
                            shuffled_mae=shuffled.mean(), measured_gain_over_shuffled=(shuffled-measured).mean(),
                            shuffle_ci_low=shuffle_lo, shuffle_ci_high=shuffle_hi,
                            addition_mae=rows.addition.mean(), calibrated_sum_mae=rows.calibrated_sum.mean()))
    return outputs
