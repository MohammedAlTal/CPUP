from itertools import combinations

import numpy as np
import pandas as pd

from .edge_stability_metrics import edge_stability_metrics
from .ensemble_display import PRIMARY_PROGRAMS


def edge_stability_estimates(
    shifts: pd.DataFrame, halves: pd.DataFrame, draws: int, seed: int,
) -> pd.DataFrame:
    """Use one common target sample for every method, RNA half and program in a bootstrap draw."""
    keys = ["target", "fold", "panel_id"]
    full = shifts.set_index(keys, verify_integrity=True).sort_index()
    split = halves.pivot(index=keys, columns="half", values="measured_shift").sort_index()
    if len(full) != 420 or not full.index.equals(split.index) or set(split) != {"A", "B"}:
        raise ValueError("Expected the same 105 targets and four programs in both RNA halves and all readouts.")
    source = full[["measured_shift", "pca_shift", "scgpt_shift"]].join(split[["A", "B"]])
    wide = source.unstack("panel_id")
    if len(wide) != 105 or not wide.index.get_level_values("target").is_unique:
        raise ValueError("Each of the 105 targets must belong to one held-out fold.")
    values = np.stack([wide[name].loc[:, list(PRIMARY_PROGRAMS)].to_numpy().T for name in source])
    if not np.isfinite(values).all():
        raise ValueError("Missing or non-finite program shifts.")
    point = edge_stability_metrics(values[None])
    random = np.random.default_rng(seed)
    indices = random.integers(0, len(wide), size=(draws, len(wide)))
    boot = {name: np.empty((draws, 6)) for name in point}
    for start in range(0, draws, 200):
        batch = indices[start:start + 200]
        samples = np.take(values, batch, axis=-1).transpose(2, 0, 1, 3)
        for name, estimates in edge_stability_metrics(samples).items():
            boot[name][start:start + len(batch)] = estimates
    records = []
    for name, result in point.items():
        lower, upper = np.quantile(boot[name], [0.025, 0.975], axis=0)
        for i, (left, right) in enumerate(combinations(PRIMARY_PROGRAMS, 2)):
            records.append({"program_a": left, "program_b": right, "metric": name,
                            "n_targets": len(wide), "estimate": result[0, i],
                            "lower_95": lower[i], "upper_95": upper[i]})
    return pd.DataFrame(records)
