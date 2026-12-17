from itertools import product

import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .graph_fold_paths import CANDIDATES


def graph_random_maps(predictions, *, programs=PRIMARY_PROGRAMS):
    """Enumerate the 81 maps of one independent neighbor per output and score each directly."""
    columns = ["observed_shift", "scale", *CANDIDATES]
    table = predictions.pivot(index=["target_a", "target_b"], columns="panel_id", values=columns)
    obs = table["observed_shift"].loc[:, list(programs)]
    scales = table["scale"].loc[:, list(programs)].to_numpy()
    left, right = np.triu_indices(4, 1)
    measured = obs.corr(method="spearman").to_numpy()[left, right]
    rows = []
    for choices in product(range(3), repeat=4):
        selected = [(CANDIDATES[k], p) for k, p in zip(choices, programs)]
        out = table.loc[:, selected]
        rho = out.corr(method="spearman").to_numpy()[left, right]
        errors = np.abs(out.to_numpy() - obs.to_numpy()) / scales
        mapping = {p: [q for q in programs if q != p][k] for p, k in zip(programs, choices)}
        rows.append({**mapping, "standardized_mae": errors.mean(), "mean_absolute_gap": np.abs(rho - measured).mean()})
    return pd.DataFrame(rows)
