import numpy as np
import pandas as pd

from .graph_fold_paths import CANDIDATES
from .predict_v1_models import MODEL_IDS

CONTRASTS = [("ridge", "addition"), ("graph", "random"), ("ridge", "calibrated_addition"),
             ("ridge", "zero"), ("repeatability_blend", "program_blend"), ("variable", "ridge"),
             ("weighted", "uniform"), ("all", "own"), ("all", "addition"), ("uniform", "all")]


def wessels_comparisons(ensemble, graph, variance, scenario):
    """Align each method by pair and program and resample differences on complete pairs."""
    keys = ["target_a", "target_b", "panel_id"]
    e, g, v = [x.set_index(keys, verify_integrity=True).sort_index() for x in (ensemble, graph, variance)]
    if (not e.index.equals(g.index) or not e.index.equals(v.index) or len(e) != 544
            or not np.allclose(e.observed_shift, g.observed_shift) or not np.allclose(e.ridge, v.fixed * v.scale)
            or not np.allclose(e.observed_shift, v.observed * v.scale) or not np.allclose(g.scale, e.scale)):
        raise ValueError("Forecast alignment or fixed ridge parity failed.")
    point = e[list(MODEL_IDS)].join(g[["own", "all", "graph", "weighted", "uniform"]])
    point["variable"] = v.variable * v.scale
    errors = point.sub(e.observed_shift, axis=0).abs().div(e.scale, axis=0)
    errors["random"] = g[list(CANDIDATES)].sub(e.observed_shift, axis=0).abs().mean(axis=1) / e.scale
    if not np.isfinite(errors.to_numpy()).all():
        raise ValueError("Missing or non-finite predictions.")
    pair = errors.groupby(level=[0, 1]).mean()
    boot = np.random.default_rng(4548).integers(len(pair), size=(10000, len(pair)))
    contrasts = []
    for first, second in CONTRASTS:
        diff = (pair[first] - pair[second]).to_numpy()
        low, high = np.quantile(diff[boot].mean(axis=1), [.025, .975])
        contrasts.append(dict(scenario=scenario, first=first, second=second, difference=diff.mean(),
                              lower_95=low, upper_95=high, wins=int((diff < 0).sum()), n_pairs=len(diff)))
    means = errors.groupby(level=2).mean()
    means.loc["overall"] = pair.mean()
    scores = means.reset_index().melt(id_vars="panel_id", var_name="model", value_name="mae")
    return scores.assign(scenario=scenario), pd.DataFrame(contrasts), pair.reset_index()
