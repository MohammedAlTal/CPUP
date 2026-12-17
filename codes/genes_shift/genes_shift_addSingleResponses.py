import numpy as np
import pandas as pd


def add_single_responses(
    pairs: pd.DataFrame, singles: pd.DataFrame, panel_definition: dict,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum the two measured single responses for each eligible pair and derive program scales from singles."""
    panels = [p["id"] for p in panel_definition["panels"] if p["role"] == "primary"]
    primary = singles.loc[singles["role"].eq("primary")].copy()
    if set(primary["panel_id"]) != set(panels):
        raise ValueError("The measured primary IDs must match the signed panel definition.")
    if primary.groupby("target")["n_cells"].nunique().ne(1).any():
        raise ValueError("A single target has inconsistent cell counts across primary panels.")
    eligible = primary.loc[primary["n_cells"].ge(30)]
    matrix = eligible.pivot(index="target", columns="panel_id", values="score").reindex(columns=panels)
    if matrix.empty or not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("Each eligible single needs a finite measured response for every primary program.")
    scale = matrix.pow(2).mean(axis=0).pow(0.5).rename("single_rms").reset_index()
    scale["n_single_targets"] = len(matrix)
    scale["scale"] = scale["single_rms"].clip(lower=0.05)
    scale = scale[["panel_id", "n_single_targets", "single_rms", "scale"]]

    key = ["target_a", "target_b"]
    conditions = pairs.loc[pairs["eligible"], [*key, "split", "development_fold"]].copy()
    if (conditions.empty or conditions.duplicated(key).any()
            or not conditions["target_a"].lt(conditions["target_b"]).all()
            or not conditions["split"].isin(["development", "test"]).all()):
        raise ValueError("Eligible pairs must have unique canonical keys and a development or test assignment.")
    if not conditions["split"].eq("development").equals(conditions["development_fold"].notna()):
        raise ValueError("Only development pairs may have a development fold.")
    if not set(conditions["target_a"]).union(conditions["target_b"]).issubset(matrix.index):
        raise ValueError("Every pair needs measured single responses for both parents.")

    forecasts = conditions.merge(pd.DataFrame({"panel_id": panels}), how="cross")
    for slot in ("a", "b"):
        parent = eligible[["target", "panel_id", "score"]].rename(
            columns={"target": f"target_{slot}", "score": f"single_{slot}_score"},
        )
        forecasts = forecasts.merge(parent, on=[f"target_{slot}", "panel_id"], how="left", validate="many_to_one")
    forecasts["additive_score"] = forecasts["single_a_score"] + forecasts["single_b_score"]
    return forecasts.sort_values(key, kind="stable").reset_index(drop=True), scale
