import numpy as np
import pandas as pd

from .ensemble_display import MODEL_LABELS, PRIMARY_PROGRAMS
from .ensemble_paired_comparisons import ensemble_paired_comparisons
from .ensemble_program_relationships import ensemble_program_relationships


def evaluate_ensemble(predictions: pd.DataFrame, labels: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Align forecasts with measured double shifts and score the eight models on identical pairs and programs."""
    pair = ["target_a", "target_b"]
    key = [*pair, "panel_id"]
    folds = ["development_fold"] if "development_fold" in predictions and "development_fold" in labels else []
    models = list(MODEL_LABELS)
    forecasts = predictions[[*key, *folds, "scale", *models]]
    observed = labels[[*key, *folds, "observed_shift", "n_cells"]]
    if (forecasts.empty or forecasts[key].isna().any().any() or observed[key].isna().any().any()
            or forecasts.duplicated(key).any() or observed.duplicated(key).any()):
        raise ValueError("Each evaluated pair and program must appear once with complete identifiers.")
    if forecasts["target_a"].ge(forecasts["target_b"]).any():
        raise ValueError("Forecasts require canonical unordered pair identifiers.")
    rows = forecasts.merge(observed, on=[*key, *folds], how="outer", indicator=True, validate="one_to_one")
    if not rows["_merge"].eq("both").all():
        raise ValueError("Forecast and measurement keys must agree exactly for the evaluated cohort.")
    if set(rows["panel_id"]) != set(PRIMARY_PROGRAMS) or not rows.groupby(pair).size().eq(4).all():
        raise ValueError("Each pair must contribute exactly one response for every signed primary program.")
    if (not np.isfinite(rows[[*models, "observed_shift", "scale", "n_cells"]].to_numpy()).all()
            or rows["scale"].le(0).any() or rows["n_cells"].le(0).any()
            or rows.groupby("panel_id")["scale"].nunique().ne(1).any()
            or rows.groupby(pair)["n_cells"].nunique().ne(1).any()):
        raise ValueError("Scores must be finite, scales fixed per program and cell counts positive per pair.")
    if folds and (rows["development_fold"].isna().any() or rows.groupby(pair)["development_fold"].nunique().ne(1).any()):
        raise ValueError("All measured programs for a development pair must share one held-out fold.")

    long = rows.melt(id_vars=[*key, *folds, "scale", "observed_shift", "n_cells"],
                     value_vars=models, var_name="model", value_name="predicted_shift")
    long["absolute_error_log2"] = (long["predicted_shift"] - long["observed_shift"]).abs()
    long["standardized_absolute_error"] = long["absolute_error_log2"] / long["scale"]
    pair_errors = long.groupby([*pair, *folds, "model"], as_index=False).agg(
        n_cells=("n_cells", "first"), n_programs=("panel_id", "size"),
        standardized_mae=("standardized_absolute_error", "mean"),
    )
    overall = pair_errors.groupby("model", as_index=False).agg(
        n_pairs=("standardized_mae", "size"), standardized_mae=("standardized_mae", "mean"),
    ).assign(panel_id="all_primary", n_programs=len(PRIMARY_PROGRAMS), mae_log2=np.nan)
    programs = long.groupby(["model", "panel_id"], as_index=False).agg(
        n_pairs=("predicted_shift", "size"), standardized_mae=("standardized_absolute_error", "mean"),
        mae_log2=("absolute_error_log2", "mean"),
    ).assign(n_programs=1)
    metrics = pd.concat([overall, programs], ignore_index=True)
    metrics["rank"] = metrics.groupby("panel_id")["standardized_mae"].rank(method="min").astype(int)
    metrics = metrics.sort_values(["panel_id", "rank", "model"]).reset_index(drop=True)
    comparisons, sensitivity = ensemble_paired_comparisons(pair_errors)
    return {
        "model_metrics": metrics, "pair_errors": pair_errors, "paired_comparisons": comparisons,
        "parent_sensitivity": sensitivity, "program_relationships": ensemble_program_relationships(rows),
    }
