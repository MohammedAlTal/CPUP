"""Predict a held split with the registered program-wise residual ridge."""
import numpy as np

from ..ensemble_parent_features import ensemble_parent_features
from ..family_models.fit_parent_components import fit_parent_components
from ..family_models.scope_predictions import scope_predictions


def predict_ridge_scope(anchors, panels, parents, train, test, train_outcomes, scale):
    """Fit three PCs and the fixed ridge on training data, then return RNA-scale predictions."""
    pa, pb = parents
    if (np.any(train & test) or len(train) != len(pa) or np.count_nonzero(train) < 2
            or not np.any(test) or train_outcomes.shape != (train.sum(), anchors.shape[1])):
        raise ValueError("Expected compatible, disjoint training and prediction pair sets.")
    if (panels.ndim != 3 or panels.shape[1] != len(anchors) or panels.shape[2] < 3
            or scale.shape != (anchors.shape[1],) or not np.isfinite(panels).all()
            or np.any(scale <= 0) or not np.isfinite(scale).all()):
        raise ValueError("Invalid target, program or assignment axes.")
    train_parents = np.unique(np.r_[pa[train], pb[train]])
    norm = anchors / scale
    base = ensemble_parent_features(norm[pa], norm[pb])[None]
    add = base[0, test, :, 0]
    observed = np.full(base.shape[1:3], np.nan)
    observed[train] = train_outcomes / scale
    core = (add + scope_predictions(base, None, observed, train, test)["q"]) * scale
    forecasts = np.empty((len(panels), test.sum(), len(scale)), dtype=float)
    # Ridge needs only full single profiles; the empty half axis skips unused ensemble views.
    empty_halves = np.empty((0, 2, *panels.shape[1:]), dtype=float)
    for draw, singles in enumerate(panels):
        features, _ = fit_parent_components(singles, empty_halves, train_parents, pa, pb)
        correction = scope_predictions(base, features, observed, train, test)["q"]
        forecasts[draw] = (add + correction) * scale
    return forecasts, core, add * scale
