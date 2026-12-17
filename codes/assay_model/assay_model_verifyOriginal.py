import numpy as np
import pandas as pd


def verify_original(predictions, archive, seed):
    """Independently align and replay the original no-panel and measured-panel forecasts for both models."""
    keys = ["pair_id", "development_fold", "panel_id", "input_half", "truth_half"]
    columns = [*keys, "seed", "scenario", "observed", "scale"]
    models = ["ridge", "ensemble"]
    old = pd.read_csv(archive, usecols=columns + [m+"_"+a for m in models for a in ["singles","measured"]])
    ref = old.loc[old.seed.eq(seed) & old.scenario.eq("mixed")].set_index(keys, verify_integrity=True).sort_index()
    checks = {}
    for assay, suffix in [("none","singles"), ("original","measured")]:
        pred = predictions.loc[predictions.assay.eq(assay)].set_index(keys, verify_integrity=True).sort_index()
        pd.testing.assert_index_equal(pred.index, ref.index)
        for column in [*models,"observed","scale"]:
            expected = ref[column+"_"+suffix] if column in models else ref[column]
            error = float(np.abs(pred[column] - expected).max())
            if not np.isfinite(error) or error > 1e-8:
                raise ValueError(f"Original assay replay failed for {assay}, {column}: {error}")
            checks[assay+"_"+column] = error
    return checks
