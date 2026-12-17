from itertools import combinations

import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .graph_errors import COMPARISONS, METHODS
from .graph_fold_paths import CANDIDATES


def graph_relationships(predictions, draws=10000, *, programs=PRIMARY_PROGRAMS, n_pairs=104):
    """Rank each paired sample and average random correlations and their absolute errors separately."""
    columns = ["observed_shift", *METHODS, *CANDIDATES]
    wide = predictions.pivot(index=["target_a", "target_b"], columns="panel_id", values=columns)
    values = np.stack([wide[k].loc[:, list(programs)].to_numpy().T for k in columns])
    if values.shape != (10, 4, n_pairs) or not np.isfinite(values).all():
        raise ValueError("Expected complete four-program forecasts for every frozen pair.")
    samples = np.vstack((np.arange(n_pairs), np.random.default_rng(4548).integers(n_pairs, size=(draws, n_pairs))))
    left, right = np.triu_indices(4, 1)
    records, gaps = [], []
    for start in range(0, len(samples), 128):
        block = np.take(values, samples[start:start + 128], axis=-1).transpose(2, 0, 1, 3)
        rows = block.reshape(-1, n_pairs)
        ranks = pd.DataFrame(rows).rank(method="average", axis=1).to_numpy(copy=True).reshape(block.shape)
        ranks -= ranks.mean(axis=-1, keepdims=True)
        norms = np.linalg.norm(ranks, axis=-1, keepdims=True)
        if np.any(norms == 0):
            raise ValueError("A bootstrap program had undefined ranks.")
        ranks /= norms
        corr = ranks @ ranks.swapaxes(-1, -2)
        observed = corr[:, 0, left, right]
        methods = corr[:, 1:-3, left, right]
        candidates = ranks[:, -3:]
        random = np.einsum("bicn,bjcn->bijc", candidates[:, :, left], candidates[:, :, right])
        random_gap = np.abs(random - observed[:, None, None, :]).mean(axis=(1, 2))
        gap = np.concatenate((np.abs(methods - observed[:, None, :]), random_gap[:, None, :]), axis=1)
        gaps.append(gap)
        if start == 0:
            estimates = np.vstack((methods[0], random[0].mean(axis=(0, 1))))
            for i, model in enumerate((*METHODS, "random")):
                for j, (a, b) in enumerate(combinations(programs, 2)):
                    records.append({"model": model, "program_a": a, "program_b": b, "n_pairs": n_pairs,
                                    "observed_rho": observed[0, j], "predicted_rho": estimates[i, j],
                                    "absolute_gap": gap[0, i, j]})
    methods = [*METHODS, "random"]
    errors = np.concatenate(gaps, axis=0)
    comparisons = []
    for a, b in COMPARISONS:
        delta = errors[:, methods.index(a)] - errors[:, methods.index(b)]
        delta = np.column_stack((delta, delta.mean(axis=1)))
        low, high = np.quantile(delta[1:], [.025, .975], axis=0)
        for j, (left, right) in enumerate([*combinations(programs, 2), ("overall", "overall")]):
            comparisons.append({"first": a, "second": b, "program_a": left, "program_b": right,
                                "difference": delta[0, j], "lower_95": low[j], "upper_95": high[j]})
    return {"relationships": pd.DataFrame(records), "edge-contrasts": pd.DataFrame(comparisons)}
