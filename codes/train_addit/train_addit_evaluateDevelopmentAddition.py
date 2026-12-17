import numpy as np
import pandas as pd


def evaluate_development_addition(
    predictions: pd.DataFrame, observed: pd.DataFrame, scales: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Match additive predictions to development labels and summarize errors across programs and pairs."""
    pair = ["target_a", "target_b"]
    keys = [*pair, "development_fold", "panel_id"]
    development = predictions.loc[predictions["split"].eq("development")].drop(columns="split")
    comparisons = development.merge(
        observed[[*keys, "observed_shift", "n_cells"]], on=keys, how="outer", validate="one_to_one", indicator=True,
    )
    if comparisons.empty or not comparisons["_merge"].eq("both").all():
        raise ValueError("Measured rows must cover exactly the frozen development pair, fold and program keys.")
    comparisons = comparisons.drop(columns="_merge").merge(
        scales[["panel_id", "scale"]], on="panel_id", how="left", validate="many_to_one",
    )
    if (not np.isfinite(comparisons[["observed_shift", "additive_score", "scale"]].to_numpy()).all()
            or comparisons["scale"].le(0).any()):
        raise ValueError("Development measurements and forecasts must be finite with a positive program scale.")
    comparisons["residual"] = comparisons["observed_shift"] - comparisons["additive_score"]
    comparisons["absolute_error"] = comparisons["residual"].abs()
    comparisons["standardized_absolute_error"] = comparisons["absolute_error"] / comparisons["scale"]
    pair_errors = comparisons.groupby([*pair, "development_fold"], as_index=False).agg(
        n_programs=("panel_id", "size"), standardized_mae=("standardized_absolute_error", "mean"),
    )
    if not pair_errors["n_programs"].eq(len(scales)).all():
        raise ValueError("All development pairs must contribute one error for each primary program.")
    per_panel = comparisons.groupby("panel_id").agg(
        n_pairs=("residual", "size"), mae_log2=("absolute_error", "mean"),
        standardized_mae=("standardized_absolute_error", "mean"),
    ).reindex(scales["panel_id"]).reset_index()
    per_panel["scope"] = "program"
    per_panel["n_programs"] = 1
    per_panel["n_comparisons"] = per_panel["n_pairs"]
    overall = pd.DataFrame([{
        "scope": "overall", "panel_id": "all_primary", "n_pairs": len(pair_errors), "n_programs": len(scales),
        "n_comparisons": len(comparisons), "mae_log2": np.nan,
        "standardized_mae": pair_errors["standardized_mae"].mean(),
    }])
    metrics = pd.concat([overall, per_panel[overall.columns]], ignore_index=True)
    return {
        "development_comparisons": comparisons, "development_metrics": metrics, "development_pair_errors": pair_errors,
    }
