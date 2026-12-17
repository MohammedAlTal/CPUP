import numpy as np
import pandas as pd


def development_inputs(root, dataset):
    """Load development reference outcomes and the parent singles needed to reproduce the common-outcome task."""
    keys = ["targets", "target_a", "target_b", "folds", "anchor_ids", "full_anchor", "half_anchor",
            "dev_anchor", "masked_families", "masked_panel_ids", "full_masked", "half_masked"]
    with np.load(root / "results/family_inputs" / f"{dataset}.npz", allow_pickle=False) as archive:
        data = {key: archive[key] for key in keys}
    targets = pd.Index(data["targets"])
    pairs = (data["target_a"], data["target_b"])
    parents = tuple(targets.get_indexer(side) for side in pairs)
    n_pairs = {"norman": 104, "wessels": 136}[dataset]
    if (len(data["folds"]) != n_pairs or set(data["folds"]) != set(range(1, 6))
            or not pd.MultiIndex.from_arrays(pairs).is_unique or not targets.is_unique
            or min(parent.min() for parent in parents) < 0):
        raise ValueError("Frozen development pair, fold or parent identities are incomplete.")
    if data["dev_anchor"].shape != (n_pairs, 32) or not pd.Index(data["anchor_ids"]).is_unique:
        raise ValueError("Expected 32 fixed RNA reference outcomes per pair.")
    return data, pairs, parents
