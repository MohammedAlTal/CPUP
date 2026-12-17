import numpy as np
import pandas as pd


def validate_guide_forecasts(data, root, cohort, study):
    """Check that each comparison uses the same registered pair folds, RNA truth and matched counting units."""
    primary = {"matched_mixed", "guide_primary", "guide_swapped"}
    fixed = {f"fixed_{kind}_{ref}" for kind in ("mixed", "opposite") for ref in ("primary", "swapped")}
    expected = primary if study == "registered_views" else fixed
    keys = ["scenario", "input_half", "pair_id", "panel_id"]
    fields = ["development_fold", "input_order", "truth_order", "truth_half", "input_cells", "truth_cells",
              "scale", "observed"]
    if (set(data.scenario) != expected or set(data.assay) != {"none", "original", "cell_cycle"}
            or data.duplicated([*keys, "assay"]).any() or set(data.pair_id) != set(cohort.index)
            or set(data.input_half) != {"A", "B"} or data.input_half.eq(data.truth_half).any()
            or len(data) != len(expected)*2*86*30*3):
        raise ValueError("Missing or duplicated view of a held-out pair, or unexpected assay.")
    np.testing.assert_array_equal(data.development_fold, cohort.loc[data.pair_id, "development_fold"])
    base = data.loc[data.assay.eq("none")].set_index(keys)[fields].sort_index()
    for assay in ("original", "cell_cycle"):
        candidate = data.loc[data.assay.eq(assay)].set_index(keys)[fields].sort_index()
        pd.testing.assert_frame_equal(candidate, base)
    if study == "registered_views":
        archived = pd.read_csv(root / "results/cross_panel_models/wessels-predictions.csv.gz",
                               usecols=[*keys, "scale", "observed", "ridge_singles", "ensemble_singles",
                                        "ridge_measured", "ensemble_measured"])
        archived = archived.loc[archived.scenario.isin(expected)].set_index(keys, verify_integrity=True).sort_index()
        pd.testing.assert_index_equal(archived.index, base.index)
        np.testing.assert_allclose(base[["observed", "scale"]], archived[["observed", "scale"]], atol=1e-9, rtol=0)
        for assay, kind in [("none", "singles"), ("original", "measured")]:
            new = data.loc[data.assay.eq(assay)].set_index(keys).sort_index()
            np.testing.assert_allclose(new[["ridge", "ensemble"]], archived[["ridge_"+kind, "ensemble_"+kind]],
                                       atol=1e-8, rtol=0)
    else:
        blind = data.loc[data.assay.eq("none")].copy()
        blind["ref"] = blind.scenario.str.rsplit("_", n=1).str[-1]
        compare = ["ref", "input_half", "pair_id", "panel_id", "truth_order", "truth_half"]
        fields = ["observed", "scale", "development_fold", "truth_cells", "input_cells", "ridge", "ensemble"]
        mixed = blind.loc[blind.scenario.str.contains("_mixed_")].set_index(compare)[fields].sort_index()
        opposite = blind.loc[blind.scenario.str.contains("_opposite_")].set_index(compare)[fields].sort_index()
        pd.testing.assert_frame_equal(mixed, opposite)
