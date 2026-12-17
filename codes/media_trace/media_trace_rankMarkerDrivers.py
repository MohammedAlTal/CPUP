import numpy as np


def rank_marker_drivers(markers):
    """Rank native pooled marker contributions and compare their signed values across both guide orders."""
    keys = ["pair_id", "program_id"]
    identity = [*keys, "stable_gene_id", "wessels_symbol", "full_direction"]
    scores = markers.loc[markers.rule.eq("log") & markers.readout.eq("log")].copy()
    pooled = scores.loc[scores.assignment.eq("pooled"), [*identity, "weight", "weighted_native"]]
    pooled = pooled.rename(columns={"weighted_native": "pooled_contribution"})
    ordered = scores.loc[scores.assignment.ne("pooled")].copy()
    ordered["view"] = ("order" + ordered.guide_order.astype(int).astype(str) + "_ref" +
                       ordered.parent_half + "_contribution")
    views = ["order1_refA_contribution", "order1_refB_contribution",
             "order2_refA_contribution", "order2_refB_contribution"]
    wide = ordered.pivot(index=identity, columns="view", values="weighted_native")
    result = pooled.merge(wide[views], on=identity, validate="one_to_one")
    if len(result) != len(pooled) or not np.isfinite(result[views]).all().all():
        raise ValueError("Every frozen marker requires a pooled contribution and four guide-order measurements.")
    direction = result.full_direction.map({"above": 1, "below": -1})
    result["aligned_pooled"] = direction * result.pooled_contribution
    absolute = result.pooled_contribution.abs()
    magnitude = absolute.groupby([result[k] for k in keys]).transform("sum")
    if magnitude.le(0).any() or direction.isna().any():
        raise ValueError("A ranked response must have a known direction and a measurable departure.")
    result["pooled_absolute_share"] = absolute / magnitude
    aligned = result[views].mul(direction, axis=0)
    result["order_views_in_event_direction"] = aligned.gt(0).sum(axis=1)
    result["weakest_aligned_order_contribution"] = aligned.min(axis=1)
    result = result.sort_values([*keys, "aligned_pooled", "wessels_symbol", "stable_gene_id"],
                                ascending=[True, True, False, True, True])
    result.insert(2, "marker_rank", result.groupby(keys).cumcount() + 1)
    return result.reset_index(drop=True)
