import numpy as np
import pandas as pd


def ridge_development_rows(
    comparisons: pd.DataFrame, pairs: pd.DataFrame, scales: pd.DataFrame,
) -> pd.DataFrame:
    """Align all development outcomes and parent responses with their frozen folds and single-response scales."""
    pair = ["target_a", "target_b"]
    keys = [*pair, "development_fold", "panel_id"]
    measurements = ["single_a_score", "single_b_score", "observed_shift", "additive_score"]
    rows = comparisons[[*keys, "n_cells", "scale", *measurements]].copy()
    if rows[keys].isna().any().any():
        raise ValueError("Development pairs, folds and program identifiers must be present.")
    reversed_pair = rows["target_a"] > rows["target_b"]
    for first, second in (pair, ["single_a_score", "single_b_score"]):
        rows.loc[reversed_pair, [first, second]] = rows.loc[reversed_pair, [second, first]].to_numpy()

    cohort = pairs.loc[pairs["split"].eq("development"), [*pair, "development_fold", "n_cells"]]
    if (cohort.duplicated(pair).any() or (cohort["target_a"] >= cohort["target_b"]).any()
            or set(cohort["development_fold"]) != {1, 2, 3, 4, 5}):
        raise ValueError("The frozen development rows must contain unique canonical pairs in five folds.")
    if scales.empty or scales["panel_id"].duplicated().any():
        raise ValueError("Supply one single-response scale per program.")
    expected = cohort.merge(scales[["panel_id", "scale"]], how="cross")
    rows = rows.merge(expected, on=keys, how="outer", validate="one_to_one",
                      indicator=True, suffixes=("", "_frozen"))
    if not rows["_merge"].eq("both").all():
        raise ValueError("Measurements must match exactly the frozen development pairs, folds and programs.")
    if (not np.isfinite(rows[[*measurements, "scale", "scale_frozen"]].to_numpy()).all()
            or (rows["scale"] <= 0).any()
            or not np.allclose(rows["scale"], rows["scale_frozen"], rtol=1e-12, atol=0)
            or not rows["n_cells"].eq(rows["n_cells_frozen"]).all()):
        raise ValueError("Check finite scores, frozen scales and development cell counts.")
    if not np.allclose(rows["additive_score"], rows["single_a_score"] + rows["single_b_score"],
                       rtol=1e-12, atol=1e-12):
        raise ValueError("Each additive forecast must equal the sum of the two parent responses.")
    rows["scale"] = rows["scale_frozen"]
    return rows[[*keys, "n_cells", "scale", *measurements]].sort_values(keys).reset_index(drop=True)
