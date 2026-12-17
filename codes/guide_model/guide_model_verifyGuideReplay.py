import numpy as np
import pandas as pd


def verify_guide_replay(predictions, prior_path):
    """Require a row-by-row match to archived no-assay and original-assay fits across three guide assignments."""
    index = ["scenario", "input_half", "truth_half", "pair_id", "development_fold", "panel_id"]
    measures = ["observed", "scale", "input_cells", "truth_cells"]
    prior = pd.read_csv(prior_path, usecols=[*index, *measures, "ridge_singles", "ensemble_singles",
                                            "ridge_measured", "ensemble_measured"])
    reference = prior.loc[prior.scenario.isin(predictions.scenario.unique())].set_index(index, verify_integrity=True).sort_index()
    if len(reference) != 3*2*86*30:
        raise ValueError("The archived reciprocal-guide and matched mixed observations are incomplete.")
    errors = {}
    for assay, arm in [("none", "singles"), ("original", "measured")]:
        current = predictions.loc[predictions.assay.eq(assay)].set_index(index, verify_integrity=True).sort_index()
        pd.testing.assert_index_equal(current.index, reference.index)
        for key in ["ridge", "ensemble", *measures]:
            expected = reference[key+"_"+arm] if key in ("ridge", "ensemble") else reference[key]
            error = float(np.abs(current[key]-expected).max())
            np.testing.assert_allclose(current[key], expected, rtol=0, atol=1e-8)
            errors[assay+"_"+key] = error
    return errors
