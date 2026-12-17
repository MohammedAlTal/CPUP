import numpy as np
import pandas as pd


def read_transfer_screen(root, screen, training=False):
    """Read whitelisted inputs, exposing hidden double RNA only when this screen supplies training labels."""
    expected_pairs, seed = {"norman": (104, 4480), "wessels": (136, 4500)}[screen]
    results = root / "results"
    with np.load(results/"cross_panel_inputs"/(screen+".npz"), allow_pickle=False) as frozen:
        data = {key: frozen[key] for key in ("targets", "target_a", "target_b", "pair_ids", "folds",
                                             "programs", "centers", "full_single")}
        ids = pd.Index(data["programs"])
        center = ids.get_indexer(data["centers"])
        hidden = ~ids.isin(data["centers"])
        if frozen["seeds"][0] != seed or center.min() < 0 or hidden.sum() != 30:
            raise ValueError("Unexpected frozen cell split or measured/hidden program definitions.")
        if training:
            data["half_single"] = frozen["half_single"]
            data["outcome"] = frozen["half_double"][0][:, :, hidden]
        cell_counts = frozen["half_double_cells"][0]

    selected = ["original", "cell_cycle"]
    with np.load(results/"rotation_inputs"/(screen+".npz"), allow_pickle=False) as assays:
        for key in ("targets", "target_a", "target_b", "pair_ids", "folds"):
            np.testing.assert_array_equal(data[key], assays[key])
        np.testing.assert_array_equal(cell_counts, assays["half_double_cells"])
        arms = pd.Index(assays["panels"]).get_indexer(selected)
        if arms.min() < 0:
            raise ValueError("The two registered assays must be present.")
        data["assay_ids"] = np.array(selected)
        data["score_names"] = assays["score_names"][arms]
        data["assay_single"] = np.take(assays["full_single"], arms, axis=1)
        # This archive stores central assays only. Its marker sets are disjoint from all hidden scores.
        data["measured"] = np.take(assays["half_double"], arms, axis=2)
        np.testing.assert_allclose(data["assay_single"][:, 0], data["full_single"][:,center], atol=1e-12, rtol=0)
    np.testing.assert_array_equal(data["score_names"][0], data["centers"])
    if len(data["pair_ids"]) != expected_pairs or len(set(data["pair_ids"])) != expected_pairs or set(data["folds"]) != set(range(1,6)):
        raise ValueError("Unexpected development pair register or fold IDs.")
    if not all(np.isfinite(data[key]).all() for key in ("full_single","assay_single","measured")):
        raise ValueError("Nonfinite transfer inputs.")
    if training and not all(np.isfinite(data[key]).all() for key in ("half_single","outcome")):
        raise ValueError("Nonfinite source measurements.")
    data["hidden"] = data["programs"][hidden]
    data["scale"] = np.maximum(.05, np.sqrt(np.square(data["full_single"]).mean(axis=0)))
    data["assay_scale"] = np.maximum(.05, np.sqrt(np.square(data["assay_single"]).mean(axis=0)))
    return data
