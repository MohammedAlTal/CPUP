import numpy as np
import pandas as pd

MODELS = ["addition", "calibrated_sum", "v1_calibrated_addition", "ridge", "ensemble", "ordinary_ensemble"]


def pair_errors(predictions, dataset, evaluation, task):
    """Verify fold and outcome alignment, then average scale-adjusted errors over endpoints within each pair."""
    keys = ["target_a", "target_b", "development_fold"]
    values = ["observed", "scale", *MODELS]
    if (predictions[[*keys, "family", "panel_id"]].duplicated().any() or
            not predictions.dataset.eq(dataset).all() or not predictions.task.eq(task).all() or
            not np.isfinite(predictions[values].to_numpy()).all() or (predictions.scale <= 0).any()):
        raise ValueError(f"Invalid forecasts for {dataset} {task}.")
    expected_pairs = 27 if evaluation == "historical" else {"norman": 104, "wessels": 136}[dataset]
    pair_keys = predictions[keys].drop_duplicates()
    expected_folds = {0} if evaluation == "historical" else set(range(1, 6))
    if (len(pair_keys) != expected_pairs or pair_keys.duplicated(keys[:2]).any() or
            set(pair_keys.development_fold) != expected_folds):
        raise ValueError(f"Expected one fold per pair and {expected_pairs} pairs for {dataset} {evaluation}.")
    common = None
    rows = []
    for family, block in predictions.groupby("family", sort=True):
        block = block.set_index([*keys, "panel_id"]).sort_index()
        endpoints = block.index.get_level_values("panel_id").nunique()
        if len(block) != endpoints * expected_pairs:
            raise ValueError(f"Incomplete pair by endpoint rectangle for {family}/{task}.")
        if task == "common":
            if endpoints != 32:
                raise ValueError("The common task requires the full fixed set of 32 anchors.")
            observed = block[["observed", "scale", "addition", "calibrated_sum"]]
            if common is None:
                common = observed
            else:
                pd.testing.assert_frame_equal(common, observed, check_exact=False, rtol=1e-10, atol=1e-12)
        errors = block[MODELS].sub(block.observed, axis=0).abs().div(block.scale, axis=0)
        paired = errors.groupby(level=keys).mean().reset_index()
        rows.append(paired.assign(dataset=dataset, evaluation=evaluation, task=task,
                                  family=family, n_endpoints=endpoints))
    return pd.concat(rows, ignore_index=True)
