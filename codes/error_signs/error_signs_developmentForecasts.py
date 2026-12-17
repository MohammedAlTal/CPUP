from hashlib import sha256

import numpy as np
import pandas as pd


INPUT_HASHES = {
    "results/program_ablation/oof-predictions.csv": "a28a6bd7054c71c523633befb953f874c37522e6a3b86e52bf24bf88f0dfd224",
    "results/pair_split/pairs.csv": "fe490d631cd554bb6b6f3ac3565550753de28a14f8f4cbf04114c7beee72ef7e",
    "results/shared_panel_freeze/endpoints.csv": "a66a1c7951c3d59750577ba81f14eee91752ce6982f98adb14f2c79f151b6d5b",
}


def development_forecasts(root):
    """Align the two archived forecasts to the frozen development pairs, folds and endpoints."""
    for name, digest in INPUT_HASHES.items():
        if sha256((root / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"The frozen input changed: {name}")
    archive = pd.read_csv(root / "results/program_ablation/oof-predictions.csv", float_precision="round_trip")
    split = pd.read_csv(root / "results/pair_split/pairs.csv").query("split == 'development'")
    endpoints = pd.read_csv(root / "results/shared_panel_freeze/endpoints.csv").query("role != 'exclude'")
    split = split[["target_a", "target_b", "development_fold", "n_cells"]].copy()
    split["pair_id"] = split.target_a + "+" + split.target_b
    expected = split.merge(endpoints[["program_id", "endpoint_label", "role"]], how="cross")
    keys = ["pair_id", "program_id"]
    baseline = archive.loc[archive.model.eq("addition")].set_index(keys, verify_integrity=True).sort_index()
    calibrated = archive.loc[archive.model.eq("sum")].set_index(keys, verify_integrity=True).sort_index()
    fields = ["target_a", "target_b", "development_fold", "n_cells", "endpoint_label", "role"]
    pd.testing.assert_frame_equal(calibrated[fields], expected.set_index(keys).sort_index()[fields], check_dtype=False)
    pd.testing.assert_frame_equal(calibrated.drop(columns=["model", "predicted", "abs_error"]),
                                  baseline.drop(columns=["model", "predicted", "abs_error"]))
    if not (len(split) == 104 and endpoints.role.value_counts().to_dict() == {"primary": 32, "sensitivity": 7}):
        raise ValueError("Unexpected Norman development cohort or panel.")
    for model in [calibrated, baseline]:
        np.testing.assert_allclose(model.abs_error, (model.observed - model.predicted).abs(), atol=1e-12, rtol=1e-12)
    np.testing.assert_allclose(baseline.predicted, baseline.parent_a + baseline.parent_b, atol=1e-12, rtol=1e-12)
    return (calibrated.drop(columns=["model", "abs_error"]).rename(columns={"predicted": "calibrated"})
            .assign(addition=baseline.predicted).reset_index())
