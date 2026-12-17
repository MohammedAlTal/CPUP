import numpy as np
import pandas as pd


def attach_destination(root, source, destination, forecasts):
    """Join independent forecast files to one fixed destination evaluation and verify the RNA and additive references."""
    unit = ["pair_id", "development_fold", "input_half", "truth_half", "panel_id", "assay"]
    assays = {"none", "original", "cell_cycle"}
    allowed_scaling = {"screen_singles", "source_singles"}
    n_pairs = {"norman": 104, "wessels": 136}[destination]
    if (set(forecasts.assay) != assays or set(forecasts.scaling) != allowed_scaling or
            set(forecasts.source) != {source} or set(forecasts.destination) != {destination}
            or forecasts.duplicated(["scaling", *unit]).any() or "observed" in forecasts
            or any(set(forecasts[h]) != {"A", "B"} for h in ["input_half", "truth_half"])
            or forecasts.input_half.eq(forecasts.truth_half).any()
            or len(forecasts) != n_pairs*30*len(assays)*2*len(allowed_scaling)):
        raise ValueError("The input file is not a complete unscored transfer experiment.")
    reference = pd.read_csv(root / "results/rotation_models" / f"{destination}-predictions.csv.gz",
                            usecols=[*unit, "scale", "observed", "ridge", "ensemble"])
    reference = reference.loc[reference.assay.isin(assays)].rename(
        columns={"ridge":"local_ridge", "ensemble":"local_ensemble", "scale":"local_scale"})
    result = forecasts.merge(reference, on=unit, how="left", validate="many_to_one")
    metrics = ["scale", "local_scale", "observed", "ridge", "ensemble", "local_ridge", "local_ensemble",
               "calibrated_sum", "addition"]
    if len(reference) != n_pairs*30*3*2 or not np.isfinite(result[metrics]).all().all():
        raise ValueError("The destination outcomes or reference forecasts do not align.")
    with np.load(root / "results/cross_panel_inputs" / f"{destination}.npz", allow_pickle=False) as f:
        pairs = pd.Index(f["pair_ids"])
        programs = pd.Index(f["programs"])
        if set(result.panel_id) != set(programs)-set(f["centers"]) or set(result.pair_id) != set(pairs):
            raise ValueError("The destination must use the thirty frozen readouts and all registered pairs.")
        i = pairs.get_indexer(result.pair_id)
        j = programs.get_indexer(result.panel_id)
        side = result.truth_half.map({"A":0, "B":1}).to_numpy()
        singles = f["full_single"]
        targets = pd.Index(f["targets"])
        parent = singles[targets.get_indexer(f["target_a"])] + singles[targets.get_indexer(f["target_b"])]
        rms = np.maximum(np.sqrt(np.square(singles).mean(axis=0)), .05)
        np.testing.assert_array_equal(result.development_fold.to_numpy(), f["folds"][i])
        np.testing.assert_allclose(result.observed, f["half_double"][0][side, i, j], atol=1e-9, rtol=0)
        np.testing.assert_allclose(result.addition, parent[i, j], atol=1e-9, rtol=0)
        np.testing.assert_allclose(result.scale, rms[j], atol=1e-9, rtol=0)
    np.testing.assert_allclose(result.scale, result.local_scale, atol=1e-9, rtol=0)
    return result
