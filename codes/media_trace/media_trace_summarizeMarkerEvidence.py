import pandas as pd


def summarize_marker_evidence(drivers, omissions):
    """Summarize support, opposing markers, concentration and single-marker decision sensitivity for four events."""
    keys = ["pair_id", "program_id"]
    ordered = omissions.loc[omissions.assignment.ne("pooled")]
    view_margins = ordered[[*keys, "guide_order", "parent_half", "original_min_ratio"]].drop_duplicates()
    if view_margins.duplicated([*keys, "guide_order", "parent_half"]).any():
        raise ValueError("Each order and reference requires one complete-program margin.")
    per_marker = ordered.groupby([*keys, "stable_gene_id"]).agg(
        all_pass=("original_pass", "all"), all_pass_omitted=("omission_pass", "all"),
        any_change=("decision_changed", "any"), n_views=("original_pass", "size"))
    if not per_marker.n_views.eq(4).all():
        raise ValueError("Each marker requires four guide-order/reference views.")
    rows = []
    for key, group in drivers.groupby(keys):
        robustness = per_marker.loc[key]
        margins = view_margins.set_index(keys).loc[[key]]
        opposing = group.loc[group.aligned_pooled.lt(0)]
        top = group.nsmallest(3, "marker_rank")
        rows.append({"pair_id": key[0], "program_id": key[1], "direction": group.full_direction.iloc[0],
                     "views_passing_of_four": int(margins.original_min_ratio.gt(1).sum()),
                     "weakest_order_ratio": margins.original_min_ratio.min(),
                     "n_markers": len(group), "pooled_supporting_markers": int(group.aligned_pooled.gt(0).sum()),
                     "supporting_all_order_views": int(group.order_views_in_event_direction.eq(4).sum()),
                     "top_three": ", ".join(top.wessels_symbol),
                     "top_three_absolute_share": top.pooled_absolute_share.sum(),
                     "top_three_matching_all_views": int(top.order_views_in_event_direction.eq(4).sum()),
                     "largest_opposing_marker": opposing.iloc[-1].wessels_symbol if len(opposing) else "",
                     "pooled_departure_log2": group.pooled_contribution.sum(),
                     "both_orders_both_assignments_pass": bool(robustness.all_pass.iloc[0]),
                     "omissions_changing_any_order_view": int(robustness.any_change.sum()),
                     "omissions_changing_joint_decision": int(robustness.all_pass.ne(robustness.all_pass_omitted).sum())})
    return pd.DataFrame(rows)
