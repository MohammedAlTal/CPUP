import numpy as np
import pandas as pd

from ..cross_panel_review.endpoint_groups import endpoint_groups


def group_losses(data):
    """Collapse physical orientations and pool program errors within each gene pair and biological group."""
    metrics = ["ridge", "ensemble", "ridge_rank1", "ridge_rank_selected",
               "matched_ridge_singles", "matched_ridge_measured", "matched_ensemble_singles", "matched_ensemble_measured"]
    keys = ["assay", "pair_id", "development_fold", "panel_id"]
    frame = data[keys].copy()
    if not np.isfinite(data[[*metrics, "observed", "scale"]]).all().all() or data.scale.le(0).any():
        raise ValueError("Invalid forecasts or RNA measurements.")
    frame[metrics] = data[metrics].sub(data.observed, axis=0).abs().div(data.scale, axis=0)
    per_endpoint = frame.groupby(keys, as_index=False)[metrics].mean()
    per_endpoint = per_endpoint.merge(endpoint_groups(), left_on="panel_id", right_index=True, validate="many_to_one")
    if per_endpoint.panel_id.nunique() != 30:
        raise ValueError("Expected the thirty original hidden programs.")
    unit = ["pair_id", "development_fold", "assay"]
    grouped = per_endpoint.groupby([*unit, "endpoint_group"], as_index=False)[metrics].mean()
    overall = per_endpoint.groupby(unit, as_index=False)[metrics].mean().assign(endpoint_group="All hidden programs")
    return pd.concat([grouped, overall], ignore_index=True)
