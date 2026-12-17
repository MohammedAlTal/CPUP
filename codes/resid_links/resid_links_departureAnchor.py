from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .response_figure_style import PANEL_LABELS
from .variance_inputs import variance_inputs


def departure_anchor(root: Path) -> pd.DataFrame:
    """Correlate measured departures from addition after resampling cells or omitting each parent."""
    data, _, _ = variance_inputs(root / "results")
    targets = pd.Index(data["targets"])
    a, b = (targets.get_indexer(data[key]) for key in ("target_a", "target_b"))
    programs = data["panels"]
    edges = np.triu_indices(len(programs), 1)
    parents = np.union1d(a, b)

    residual = data["doubles"] - data["singles"][a] - data["singles"][b]
    singles = data["single_draws"]
    draws = data["double_draws"] - singles[:, a] - singles[:, b]
    rho = spearmanr(residual, axis=0).statistic[edges]
    cell = np.stack([spearmanr(draw, axis=0).statistic[edges] for draw in draws])
    omitted = np.stack([
        spearmanr(residual[(a != parent) & (b != parent)], axis=0).statistic[edges]
        for parent in parents
    ])
    if not np.isfinite(np.vstack([rho, cell, omitted])).all():
        raise ValueError("A program has undefined rank correlation in the development measurements.")

    low, high = np.quantile(cell, [.025, .975], axis=0)
    same_sign = np.sign(omitted) == np.sign(rho)
    return pd.DataFrame({
        "panel_a": programs[edges[0]], "panel_b": programs[edges[1]],
        "label_a": [PANEL_LABELS[p] for p in programs[edges[0]]],
        "label_b": [PANEL_LABELS[p] for p in programs[edges[1]]],
        "pairs": len(residual), "rho": rho, "draws": len(draws),
        "cell_low": low, "cell_high": high,
        "cell_sign_fraction": (np.sign(cell) == np.sign(rho)).mean(axis=0),
        "parents": len(parents), "parent_min": omitted.min(axis=0),
        "parent_max": omitted.max(axis=0), "parent_sign_fraction": same_sign.mean(axis=0),
        "parent_sign_stable": same_sign.all(axis=0),
    })
