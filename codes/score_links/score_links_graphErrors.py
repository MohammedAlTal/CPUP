import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .graph_fold_paths import CANDIDATES


METHODS = ("addition", "own", "all", "graph", "weighted", "uniform")
COMPARISONS = (("graph", "random"), ("graph", "own"), ("graph", "all"), ("all", "own"),
               ("weighted", "uniform"), ("weighted", "graph"), ("uniform", "all"), ("all", "addition"))


def graph_errors(predictions, parents, *, programs=PRIMARY_PROGRAMS, n_pairs=104):
    """Compare paired losses, averaging random-neighbor errors before resampling complete pairs."""
    errors, contrasts, pair_losses = [], [], []
    scopes = {"development": predictions, "parent": parents}
    for k, group in predictions.groupby("development_fold"):
        scopes[f"fold_{k}"] = group
    indices = np.random.default_rng(4548).integers(n_pairs, size=(10000, n_pairs))
    for scope, data in scopes.items():
        raw = data[list(METHODS)].sub(data.observed_shift, axis=0).abs()
        raw["random"] = data[list(CANDIDATES)].sub(data.observed_shift, axis=0).abs().mean(axis=1)
        if not np.isfinite(raw).all().all():
            raise ValueError("Missing errors for a development pair.")
        for panel in ("overall", *programs):
            keep = data.panel_id.eq(panel) if panel != "overall" else data.panel_id.notna()
            groups = [data.loc[keep, key] for key in ("target_a", "target_b")]
            native = raw.loc[keep].groupby(groups).mean()
            losses = raw.loc[keep].div(data.loc[keep, "scale"], axis=0).groupby(groups).mean()
            row = {"scope": scope, "panel_id": panel, "n_pairs": len(losses)}
            if panel == "overall" and scope in {"development", "parent"}:
                pair_losses.append(losses.reset_index().assign(scope=scope))
            for method in raw:
                errors.append({**row, "model": method, "standardized_mae": losses[method].mean(),
                               "mae_log2": native[method].mean() if panel != "overall" else np.nan})
            if scope not in {"development", "parent"}:
                continue
            if len(losses) != n_pairs:
                raise ValueError("Incomplete paired error table.")
            for first, second in COMPARISONS:
                delta = (losses[first] - losses[second]).to_numpy()
                lo, hi = np.quantile(delta[indices].mean(axis=1), [.025, .975])
                contrasts.append({**row, "first": first, "second": second, "difference": delta.mean(),
                                  "lower_95": lo, "upper_95": hi, "first_wins": int((delta < 0).sum()),
                                  "second_wins": int((delta > 0).sum()), "ties": int((delta == 0).sum())})
    return {"errors": pd.DataFrame(errors), "contrasts": pd.DataFrame(contrasts),
            "pair-losses": pd.concat(pair_losses, ignore_index=True)}
