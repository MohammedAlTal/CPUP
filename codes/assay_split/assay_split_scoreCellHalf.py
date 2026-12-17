import numpy as np

from ..addition_scales.condition_marker_cpm import condition_marker_cpm
from ..addition_scales.program_scale_forecasts import program_scale_forecasts


def score_cell_half(pooled, markers, endpoints, pairs, scales):
    """Recompute primary marker forecasts and put all four residuals in frozen full-single units."""
    genes = sorted(markers.stable_gene_id.unique())
    archive = condition_marker_cpm(pooled, genes)
    scores, _ = program_scale_forecasts(archive, pairs, markers, endpoints)
    scales = scales.loc[scores.program_id]
    for space in ("log", "cpm"):
        scores[space + "_scale"] = scales[space + "_scale"].to_numpy()
        for model in ("log", "linear"):
            residual = scores["observed_" + space] - scores[f"{model}_null_{space}"]
            scores[f"{model}_on_{space}_residual"] = residual / scores[space + "_scale"]
    if not np.isfinite(scores.select_dtypes("number")).all().all():
        raise ValueError("Non-finite response in disjoint half.")
    return scores
