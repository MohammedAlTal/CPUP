import numpy as np
import pandas as pd

from ..family_models.forecast_group import forecast_group
from ..family_review.pair_errors import pair_errors


def family_pair_losses(dataset, family, data, pairs, parents, family_full, family_halves, reference):
    """Fit all five nested held-out folds and average the standardized error over the 32 anchor programs."""
    extra = (np.asarray(family_full, dtype=float), np.asarray(family_halves, dtype=float))
    n_panels = np.count_nonzero(data["masked_families"] == family)
    expected = (len(data["targets"]), n_panels)
    if extra[0].shape != expected or extra[1].shape != (10, 2, *expected):
        raise ValueError(f"Expected matching {dataset} {family} single-target and panel budgets.")
    if not all(np.isfinite(values).all() for values in extra):
        raise ValueError("Nonfinite randomized parent measurements.")
    frames, _, _ = forecast_group(dataset, "common", family, data["anchor_ids"], data["full_anchor"],
                                  data["half_anchor"], data["dev_anchor"], pairs, parents, data["folds"], extra)
    forecasts = pd.concat(frames, ignore_index=True)
    max_difference = None
    if reference is not None:
        keys = ["target_a", "target_b", "development_fold", "panel_id"]
        columns = ["observed", "scale", "ridge", "ensemble"]
        actual = forecasts.set_index(keys, verify_integrity=True)[columns].sort_index()
        expected = reference.loc[reference.family.eq(family)].set_index(keys, verify_integrity=True)[columns].sort_index()
        pd.testing.assert_index_equal(actual.index, expected.index)
        np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-10)
        max_difference = (actual - expected).abs().max().to_dict()
    losses = pair_errors(forecasts, dataset, "development", "common")
    keep = ["dataset", "family", "target_a", "target_b", "development_fold", "ridge", "ensemble"]
    losses = losses[keep].rename(columns={"ridge": "ridge_mae", "ensemble": "ensemble_mae"})
    return losses, max_difference
