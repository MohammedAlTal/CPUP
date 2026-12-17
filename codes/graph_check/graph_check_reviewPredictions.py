import numpy as np
import pandas as pd


def review_predictions(data, archive, dataset):
    """Match all graph forecasts to the frozen assay, raw RNA, scales, folds and independent forecasts."""
    indices = ["pair_id", "panel_id", "input_half", "development_fold"]
    primary_seed = {"norman": 4480, "wessels": 4500}[dataset]
    old = pd.read_csv(archive, usecols=[*indices, "seed", "scenario", "truth_half", "scale", "observed", "addition",
                                      "target_a", "target_b", "ridge_measured", "ensemble_measured"])
    old = old.loc[old.scenario.eq("mixed") & old.seed.eq(primary_seed)].set_index(indices, verify_integrity=True)
    graphs = {"real", "none", *(f"rewire_{i:02d}" for i in range(1, 21))}
    n_pairs = {"norman": 104, "wessels": 136}[dataset]
    if len(old) != 2 * 30 * n_pairs or set(data.graph) != graphs or set(data.dataset) != {dataset}:
        raise ValueError("The primary panel, screens or number of fits differs from the protocol.")
    if set(data.input_half) != {"A", "B"} or data.input_half.eq(data.truth_half).any():
        raise ValueError("Central measurements and outcomes must come from opposite cell halves.")
    for graph, frame in data.groupby("graph"):
        frame = frame.set_index(indices, verify_integrity=True).sort_index()
        reference = old.reindex(frame.index)
        if len(frame) != len(old) or reference.isna().any().any() or not frame.truth_half.equals(reference.truth_half):
            raise ValueError("A registered pair, program or orientation is missing.")
        np.testing.assert_allclose(frame[["observed", "scale"]], reference[["observed", "scale"]], atol=1e-9, rtol=1e-9)
        if graph == "none":
            np.testing.assert_allclose(frame[["ridge", "ensemble"]], reference[["ridge_measured", "ensemble_measured"]],
                                       atol=1e-8, rtol=0)
    if not np.isfinite(data[["observed", "ridge", "ensemble", "scale"]]).all().all() or data.scale.le(0).any():
        raise ValueError("Incomplete predictions.")
    return old
