import numpy as np
import pandas as pd

from ..cross_panel_review.endpoint_groups import endpoint_groups


def pair_guide_losses(data):
    """Average standardized errors within programs and cell views, retaining physical-direction information."""
    models = ["ridge", "ensemble"]
    metrics = [*models, *("matched_"+m+"_"+a for m in models for a in ["singles", "measured"])]
    unit = ["pair_id", "development_fold", "assay", "design", "direction", "scenario", "input_half"]
    x = data.copy()
    if not np.isfinite(x[[*metrics, "observed", "scale"]]).all().all() or x.scale.le(0).any():
        raise ValueError("A scored prediction is missing or its scale is undefined.")
    x["design"] = np.where(x.scenario.str.contains("mixed"), "mixed", "opposite")
    x["direction"] = "order_" + x.input_order.astype(str) + "_to_" + x.truth_order.astype(str)
    x.loc[x.scenario.eq("matched_mixed"), "direction"] = x.input_half + "_to_" + x.truth_half
    fixed_mixed = x.scenario.str.startswith("fixed_mixed")
    x.loc[fixed_mixed, "direction"] = "mixed_to_order_" + x.loc[fixed_mixed, "truth_order"].astype(str)
    x[metrics] = x[metrics].sub(x.observed, axis=0).abs().div(x.scale, axis=0)
    x = x.merge(endpoint_groups(), left_on="panel_id", right_index=True, validate="many_to_one")
    if x.panel_id.nunique() != 30 or x.groupby(unit).size().ne(30).any():
        raise ValueError("A cell view does not contain the same thirty hidden programs.")
    groups = x.groupby([*unit, "endpoint_group"], as_index=False)[metrics].mean()
    all_programs = x.groupby(unit, as_index=False)[metrics].mean().assign(endpoint_group="All hidden programs")
    cells = pd.concat([groups, all_programs], ignore_index=True)
    by_pair = cells.groupby(["pair_id", "development_fold", "assay", "design", "endpoint_group"], as_index=False)[metrics].mean()
    directions = all_programs.groupby(["pair_id", "assay", "design", "direction"], as_index=False)[metrics].mean()
    return by_pair, directions
