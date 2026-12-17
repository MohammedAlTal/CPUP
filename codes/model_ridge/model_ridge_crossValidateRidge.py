import numpy as np
import pandas as pd

from .fit_ridge_fold import fit_ridge_fold
from .ridge_development_rows import ridge_development_rows


def cross_validate_ridge(
    comparisons: pd.DataFrame, pairs: pd.DataFrame, scales: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Hold out each frozen fold in turn and predict its four program corrections from parent singles."""
    rows = ridge_development_rows(comparisons, pairs, scales)
    rows["observed_residual"] = rows["observed_shift"] - rows["additive_score"]
    rows["ridge_correction"] = np.nan
    fits = []
    for program, group in rows.groupby("panel_id", sort=False):
        scale = group["scale"].iloc[0]
        a = group["single_a_score"].to_numpy() / scale
        b = group["single_b_score"].to_numpy() / scale
        features = np.column_stack((a + b, np.abs(a - b), a * b))
        residual = group["observed_residual"].to_numpy() / scale
        fold_ids = group["development_fold"].to_numpy(dtype=int)
        for fold in range(1, 6):
            heldout = fold_ids == fold
            train = ~heldout
            correction, parameters = fit_ridge_fold(features[train], residual[train], features[heldout])
            rows.loc[group.index[heldout], "ridge_correction"] = correction * scale
            fits.append({"development_fold": fold, "panel_id": program, "n_train_pairs": int(train.sum()),
                         "n_heldout_pairs": int(heldout.sum()), "scale": scale, **parameters})

    if not np.isfinite(rows["ridge_correction"]).all():
        raise ValueError("Every development pair and program must receive a finite held-out correction.")
    rows["ridge_score"] = rows["additive_score"] + rows["ridge_correction"]
    rows["additive_absolute_error"] = rows["observed_residual"].abs()
    rows["ridge_absolute_error"] = (rows["observed_shift"] - rows["ridge_score"]).abs()
    for model in ("additive", "ridge"):
        rows[f"{model}_standardized_absolute_error"] = rows[f"{model}_absolute_error"] / rows["scale"]
    fits = pd.DataFrame(fits).sort_values(["development_fold", "panel_id"]).reset_index(drop=True)
    return rows, fits
