import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS


MODELS = ("addition", "ridge", "same", "opposite", "same_tuned", "opposite_tuned", "three", "twelve")
CONTRASTS = (("same", "opposite"), ("same_tuned", "opposite_tuned"), ("three", "twelve"))


def parent_training_errors(predictions, parent_holdouts):
    """Collapse paired losses before comparing arms and resample whole development pairs together."""
    pair = ["target_a", "target_b"]
    metrics, differences = [], []
    rng = np.random.default_rng(4482)
    resamples = rng.integers(104, size=(10000, 104))
    scopes = {"development": predictions, "parent": parent_holdouts,
              "both_absent": parent_holdouts.loc[parent_holdouts.partner_absent],
              "partner_seen": parent_holdouts.loc[~parent_holdouts.partner_absent]}
    for fold, group in predictions.groupby("development_fold"):
        scopes[f"fold_{fold}"] = group
    for scope, frame in scopes.items():
        native = frame[list(MODELS)].sub(frame.observed_shift, axis=0).abs()
        errors = native.div(frame.scale, axis=0)
        if not np.isfinite(errors).all().all():
            raise ValueError("Every observed double needs a finite error for each method.")
        for panel in ("overall", *PRIMARY_PROGRAMS):
            mask = frame.panel_id.eq(panel) if panel != "overall" else frame.panel_id.notna()
            keys = [frame.loc[mask, col] for col in pair]
            losses = errors.loc[mask].groupby(keys).mean()
            units = native.loc[mask].groupby(keys).mean()
            ids = {"scope": scope, "panel_id": panel, "n_pairs": len(losses)}
            for name in MODELS:
                metrics.append({**ids, "model": name, "standardized_mae": losses[name].mean(),
                                "mae_log2": units[name].mean() if panel != "overall" else np.nan})
            for left, right in CONTRASTS:
                delta = (losses[left] - losses[right]).to_numpy()
                lo, hi = np.nan, np.nan
                if scope in ("development", "parent"):
                    draws = delta[resamples].mean(axis=1)
                    lo, hi = np.quantile(draws, [0.025, 0.975])
                differences.append({**ids, "first": left, "second": right,
                                    "first_minus_second": delta.mean(), "bootstrap_p025": lo, "bootstrap_p975": hi,
                                    "first_wins": (delta < 0).sum(), "second_wins": (delta > 0).sum(),
                                    "ties": (delta == 0).sum()})
    return {"errors": pd.DataFrame(metrics), "contrasts": pd.DataFrame(differences)}
