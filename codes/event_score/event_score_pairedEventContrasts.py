import itertools

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..retrieval_bootstrap_ap import retrieval_bootstrap_ap
from .fit_event_fold import MODELS


def paired_event_contrasts(rows):
    """Bootstrap whole pairs with all programs together and recompute pooled AP for paired contrasts."""
    ordered = rows.sort_values(["pair_id", "program"])
    counts = ordered.groupby("pair_id").size()
    if (not counts.eq(32).all() or ordered.duplicated(["pair_id", "program"]).any()
            or ordered.screen.nunique() != 1):
        raise ValueError("Expected one screen with 32 unique outcomes per pair.")
    n = len(counts)
    truth = ordered.event_direction.ne(0).to_numpy().reshape(n, 32)
    rng = np.random.default_rng(4480)
    weights = np.vstack([np.ones(n), rng.multinomial(n, np.full(n, 1. / n), size=2000)])
    aps = {}
    with threadpool_limits(limits=1):
        for model in MODELS:
            scores = ordered[model + "_score"].to_numpy().reshape(n, 32)
            aps[model] = retrieval_bootstrap_ap(truth, scores, weights)
    contrasts = []
    for model, base in itertools.combinations(("partner", "ridge", "calibrated", "unweighted", "singles_tail"), 2):
        values = aps[model] - aps[base]
        draws = values[1:][np.isfinite(values[1:])]
        low, high = np.quantile(draws, [.025, .975])
        contrasts.append(dict(screen=ordered.screen.iloc[0], model=model, reference=base, metric="average_precision",
                              difference=values[0], low_95=low, high_95=high, valid_draws=len(draws)))
    return pd.DataFrame(contrasts)
