import numpy as np
import pandas as pd


def validate_rotation(data, root, dataset, assays):
    """Match every forecast to the registered pairs, cell views, hidden RNA, scales and historical baseline."""
    keys = ["pair_id", "development_fold", "input_half", "panel_id"]
    expected = {"norman": 104, "wessels": 136}[dataset]
    seed = {"norman": 4480, "wessels": 4500}[dataset]
    models = ["ridge", "ensemble"]
    old_cols = [m + "_" + a for m in models for a in ("singles", "measured")]
    legacy = pd.read_csv(root / "results/cross_panel_models" / (dataset + "-predictions.csv.gz"),
                         usecols=[*keys, "observed", "scale", "truth_half", *old_cols, "seed", "scenario"])
    old = legacy.query("scenario == 'mixed' and seed == @seed").set_index(keys, verify_integrity=True).sort_index()
    if (set(data.assay) != {"none", *assays} or set(data.dataset) != {dataset}
            or len(old) != 30*2*expected or data.input_half.eq(data.truth_half).any()):
        raise ValueError("The assay register, orientations or development measurements changed.")
    checked = []
    for assay, block in data.groupby("assay"):
        d = block.set_index(keys, verify_integrity=True).sort_index()
        pd.testing.assert_index_equal(d.index, old.index)
        np.testing.assert_array_equal(d.truth_half, old.truth_half)
        np.testing.assert_allclose(d[["observed", "scale"]], old[["observed", "scale"]], rtol=0, atol=1e-9)
        if assay in ("none", "original"):
            for model in models:
                arm = "singles" if assay == "none" else "measured"
                error = (d[model] - old[model + "_" + arm]).abs().max()
                if error > 1e-8:
                    raise ValueError(f"Frozen {dataset} {model} predictions changed for {assay}.")
                checked.append(dict(assay=assay, model=model, max_native_error=error,
                                    matched_scores=len(d), n_pairs=expected))
    return pd.DataFrame(checked)
