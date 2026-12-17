import numpy as np
import pandas as pd


def local_reference(root, destination, assay, data, scale, truth):
    """Recover the archived local five-fold ensemble scores and verify both views against their RNA labels."""
    keys = ["input_half", "pair_id", "panel_id"]
    path = root / "results/rotation_models" / f"{destination}-predictions.csv.gz"
    columns = [*keys, "dataset", "development_fold", "assay", "truth_half", "observed", "scale", "ensemble"]
    forecasts = pd.read_csv(path, usecols=columns)
    records = forecasts.loc[forecasts.assay.eq(assay)]
    order = pd.MultiIndex.from_product((["A", "B"], data["pair_ids"], data["hidden"]), names=keys)
    if len(records) != len(order):
        raise ValueError("Unexpected size of the archived local ensemble reference.")
    frame = records.set_index(keys, verify_integrity=True).reindex(order)
    shape = truth.shape
    if not frame.dataset.eq(destination).all() or not np.isfinite(frame.ensemble).all():
        raise ValueError("Incomplete archived local reference.")
    np.testing.assert_array_equal(frame.truth_half.to_numpy().reshape(shape),
                                  np.broadcast_to(np.array(["B", "A"])[:, None, None], shape))
    np.testing.assert_array_equal(frame.development_fold.to_numpy().reshape(shape),
                                  np.broadcast_to(data["folds"][None, :, None], shape))
    np.testing.assert_allclose(frame.scale.to_numpy().reshape(shape), np.broadcast_to(scale, shape), atol=1e-9)
    np.testing.assert_allclose(frame.observed.to_numpy().reshape(shape) / scale, truth, atol=1e-9)
    return frame.ensemble.to_numpy().reshape(shape) / scale
