import numpy as np
import pandas as pd

from .variance_losses import LEVELS


def variance_contrasts(scores):
    """Resample paired forecasts together and check sensitivity to removing each parent's predictions."""
    keys = ["target_a", "target_b", "panel_id"]
    metrics = ["absolute_error", "nll", "interval_score_90", "width_90", *[f"coverage_{v}" for v in LEVELS]]
    wide = scores.set_index([*keys, "model"], verify_integrity=True)[metrics].unstack("model")
    delta = wide.xs("variable", axis=1, level="model") - wide.xs("fixed", axis=1, level="model")
    if delta.shape != (416, len(metrics)) or delta.isna().any().any():
        raise ValueError("Expected 416 matched, finite forecast comparisons.")
    pairs = delta.groupby(level=keys[:2]).mean()
    draws = np.random.default_rng(4532).integers(len(pairs), size=(10000, len(pairs)))
    groups = [("overall", pairs)]
    groups.extend((panel, group.droplevel("panel_id")) for panel, group in delta.groupby(level="panel_id"))
    rows = []
    for panel, block in groups:
        if not block.index.equals(pairs.index):
            raise ValueError("All programs must share the same pair axis.")
        for metric in metrics:
            values = block[metric].to_numpy()
            lower, upper = np.quantile(values[draws].mean(axis=1), [0.025, 0.975])
            rows.append({"panel_id": panel, "metric": metric, "variable_minus_fixed": values.mean(),
                         "paired_p025": lower, "paired_p975": upper,
                         "negative_pairs": (values < 0).sum(), "positive_pairs": (values > 0).sum(),
                         "ties": (values == 0).sum()})
    influence = []
    a, b = pairs.index.get_level_values(0), pairs.index.get_level_values(1)
    for parent in sorted(set(a) | set(b)):
        keep = (a != parent) & (b != parent)
        influence.append({"excluded_parent": parent, "pairs_remaining": keep.sum(), **pairs.loc[keep].mean()})
    return {"contrasts": pd.DataFrame(rows), "parent-influence": pd.DataFrame(influence),
            "paired-differences": pairs.reset_index()}
