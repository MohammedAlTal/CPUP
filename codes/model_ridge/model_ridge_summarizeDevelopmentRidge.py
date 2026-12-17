import numpy as np
import pandas as pd


def summarize_development_ridge(predictions: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Compare the two absolute errors on the same held-out pairs, programs and folds."""
    pair = ["target_a", "target_b"]
    rows = predictions.copy()
    if rows.empty or rows[[*pair, "panel_id", "development_fold"]].isna().any().any():
        raise ValueError("Out-of-fold predictions require complete pair, program and fold keys.")
    if rows.duplicated([*pair, "panel_id"]).any() or rows.groupby(pair)["development_fold"].nunique().ne(1).any():
        raise ValueError("Each pair must occur in one fold with one row per program.")
    if rows.groupby(pair)["panel_id"].size().ne(rows["panel_id"].nunique()).any():
        raise ValueError("Each development pair must cover every program in the comparison.")
    errors = ["additive_absolute_error", "ridge_absolute_error",
              "additive_standardized_absolute_error", "ridge_standardized_absolute_error"]
    if not np.isfinite(rows[[*errors, "observed_residual", "ridge_correction"]].to_numpy()).all():
        raise ValueError("Errors, observed residuals and predicted corrections must be finite.")
    rows["addition_standardized_mae"] = rows["additive_standardized_absolute_error"]
    rows["ridge_standardized_mae"] = rows["ridge_standardized_absolute_error"]
    rows["standardized_mae_advantage"] = rows["addition_standardized_mae"] - rows["ridge_standardized_mae"]
    pairs = rows.groupby([*pair, "development_fold"], as_index=False).agg(
        n_programs=("panel_id", "size"),
        addition_standardized_mae=("addition_standardized_mae", "mean"),
        ridge_standardized_mae=("ridge_standardized_mae", "mean"),
        standardized_mae_advantage=("standardized_mae_advantage", "mean"),
    )
    groups = [("overall", "all_primary", pairs)]
    groups.extend(("program", panel_id, frame) for panel_id, frame in rows.groupby("panel_id", sort=False))
    groups.extend(("fold", fold, frame) for fold, frame in pairs.groupby("development_fold"))
    metrics, folds = [], []
    tie_tolerance = 1e-12
    for scope, key, frame in groups:
        advantage = frame["standardized_mae_advantage"]
        better = int(advantage.gt(tie_tolerance).sum())
        worse = int(advantage.lt(-tie_tolerance).sum())
        summary = {
            "n_pairs": len(frame),
            "addition_standardized_mae": frame["addition_standardized_mae"].mean(),
            "ridge_standardized_mae": frame["ridge_standardized_mae"].mean(),
            "standardized_mae_advantage": advantage.mean(),
            "n_ridge_better": better, "n_tied": len(frame) - better - worse, "n_ridge_worse": worse,
        }
        if scope == "fold":
            folds.append({"development_fold": key, **summary})
            continue
        native_addition = native_ridge = correlation = np.nan
        if scope == "program":
            native_addition = frame["additive_absolute_error"].mean()
            native_ridge = frame["ridge_absolute_error"].mean()
            residual, correction = frame["observed_residual"], frame["ridge_correction"]
            if residual.nunique() > 1 and correction.nunique() > 1:
                correlation = correction.corr(residual)
        metrics.append({
            "scope": scope, "panel_id": key, **summary,
            "addition_mae_log2": native_addition, "ridge_mae_log2": native_ridge,
            "mae_advantage_log2": native_addition - native_ridge, "residual_correction_pearson": correlation,
        })
    return {"program_metrics": pd.DataFrame(metrics), "pair_errors": pairs, "fold_metrics": pd.DataFrame(folds)}
