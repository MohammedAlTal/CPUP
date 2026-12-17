from hashlib import sha256
import json

import numpy as np
import pandas as pd


def frozen_transfer(root, source, destination, data, scale, addition, assay="original"):
    """Align a previously frozen source ensemble with both input halves and the registered destination pairs."""
    directory = root / "results/screen_transfer_models"
    prefix = f"{source}-to-{destination}-"
    path = directory / (prefix + "predictions.csv.gz")
    receipt = json.loads((directory / (prefix + "receipt.json")).read_text())
    if receipt["destination_hidden_outcomes_read"] or sha256(path.read_bytes()).hexdigest() != receipt["sha256"][path.name]:
        raise ValueError("Source forecast does not match the original frozen transfer receipt.")
    frame = pd.read_csv(path)
    chosen = frame.loc[frame.assay.eq(assay) & frame.scaling.eq("screen_singles")]
    keys = ["input_half", "pair_id", "panel_id"]
    order = pd.MultiIndex.from_product((["A", "B"], data["pair_ids"], data["hidden"]), names=keys)
    if len(chosen) != len(order):
        raise ValueError("Unexpected number of destination predictions.")
    rows = chosen.set_index(keys, verify_integrity=True).reindex(order)
    shape = (2, len(data["pair_ids"]), len(data["hidden"]))
    if (not rows.source.eq(source).all() or not rows.destination.eq(destination).all()
            or not np.isfinite(rows[["ensemble", "addition", "scale"]]).all().all()):
        raise ValueError("Missing frozen source prediction.")
    np.testing.assert_array_equal(rows.truth_half.to_numpy().reshape(shape)[:, 0, 0], ["B", "A"])
    if rows.truth_half.eq(rows.index.get_level_values("input_half")).any():
        raise ValueError("Input and outcome cells must occupy opposite halves.")
    np.testing.assert_array_equal(rows.development_fold.to_numpy().reshape(shape),
                                  np.broadcast_to(data["folds"][None, :, None], shape))
    np.testing.assert_allclose(rows.scale.to_numpy().reshape(shape), np.broadcast_to(scale, shape), atol=1e-10)
    np.testing.assert_allclose(rows.addition.to_numpy().reshape(shape) / scale,
                               np.broadcast_to(addition, shape), atol=1e-9)
    return rows.ensemble.to_numpy().reshape(shape) / scale
