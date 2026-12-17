import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .ensemble_parent_features import ensemble_parent_features
from .fit_variance_fold import fit_variance_fold


def variance_predictions(arrays, reference, *, programs=PRIMARY_PROGRAMS):
    """Predict each development double once per program and retain the fitted training diagnostics."""
    panels, fits, training_weights = [], [], []
    targets = pd.Index(arrays["targets"])
    a, b = [targets.get_indexer(arrays[key]) for key in ("target_a", "target_b")]
    folds = arrays["folds"]
    for j, panel in enumerate(programs):
        ref = reference.loc[reference.panel_id.eq(panel)].reset_index(drop=True)
        scale = ref.scale.iloc[0]
        singles = arrays["singles"][:, j] / scale
        samples = arrays["single_draws"][:, :, j].T / scale
        x = ensemble_parent_features(singles[a], singles[b])
        draws = ensemble_parent_features(samples[a], samples[b])
        y = arrays["doubles"][:, j] / scale
        double_var = arrays["double_draws"][:, :, j].var(axis=0, ddof=1) / scale ** 2
        for fold in range(1, 6):
            test = folds == fold
            train = ~test
            predictions, diagnostic, weights = fit_variance_fold(
                x[train], y[train], draws[train], double_var[train], arrays["double_n"][train],
                folds[train], x[test], draws[test]
            )
            ids = {"panel_id": panel, "development_fold": fold}
            fits.append({**ids, **diagnostic})
            weight_table = ref.loc[train, ["target_a", "target_b", "panel_id"]].copy()
            training_weights.append(weight_table.assign(outer_fold=fold, weight=weights,
                                                        double_variance=double_var[train]))
            out = ref.loc[test, ["target_a", "target_b", "panel_id", "development_fold", "n_cells", "scale"]].copy()
            out["observed"] = y[test]
            out["addition"] = x[test, 0]
            out["repeatability_blend"] = ref.loc[test, "repeatability_blend"] / scale
            panels.append(out.assign(**predictions))
    return {"predictions": pd.concat(panels, ignore_index=True), "folds": pd.DataFrame(fits),
            "training-weights": pd.concat(training_weights, ignore_index=True)}
