import numpy as np
import pandas as pd

from ..wessels_ensemble import wessels_ensemble


def replay_core_ensemble(root, predictions):
    """Replay the original Wessels v1 training code and compare each common-anchor core forecast."""
    inputs = root / "results/family_inputs/wessels.npz"
    with np.load(inputs, allow_pickle=False) as data:
        arrays = {name: data[name] for name in ["target_a", "target_b", "targets", "folds"]}
        arrays.update(panels=data["anchor_ids"], singles=data["full_anchor"], doubles=data["dev_anchor"],
                      halves=data["half_anchor"])
    pairs = pd.read_csv(root / "results/wessels_freeze/pairs.csv").set_index(["target_a", "target_b"])
    lookup = pd.MultiIndex.from_arrays([arrays["target_a"], arrays["target_b"]])
    arrays["double_n"] = pairs.loc[lookup].n_cells.to_numpy()
    previous = wessels_ensemble(arrays)["development_predictions"]
    keys = ["target_a", "target_b", "panel_id", "development_fold"]
    previous = previous.set_index(keys, verify_integrity=True).sort_index()
    current = predictions.loc[predictions.family.eq("anchor_only")].set_index(keys, verify_integrity=True).sort_index()
    if not current.index.equals(previous.index):
        raise ValueError("v1 replay pair, fold or endpoint labels differ.")
    models = {"ridge": "ridge", "ordinary_ensemble": "program_blend", "ensemble": "repeatability_blend",
              "v1_calibrated_addition": "calibrated_addition"}
    for new_name, old_name in models.items():
        np.testing.assert_allclose(current[new_name], previous[old_name], atol=2e-10, rtol=2e-10)
