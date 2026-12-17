import numpy as np
import pandas as pd


def verify_program_views(markers, events, archived_orders):
    """Add all marker contributions and check every native pooled term, order score and archived decision."""
    keys = ["pair_id", "program_id"]
    views = [*keys, "full_direction", "assignment", "guide_order", "parent_half", "double_cells"]
    programs = markers.groupby([*views, "rule", "readout"], as_index=False, sort=True).agg(
        marker_count=("weight", "size"), weight_sum=("weight", "sum"), native_residual=("weighted_native", "sum"),
        observed_shift=("weighted_observed_shift", "sum"), expected_shift=("weighted_expected_shift", "sum"),
        normalized_residual=("weighted_standardized", "sum"), cutoff=("cutoff", "first"), scale=("scale", "first"))
    np.testing.assert_allclose(programs.weight_sum, 1)
    np.testing.assert_allclose(programs.native_residual, programs.observed_shift - programs.expected_shift,
                               atol=1e-10, rtol=1e-12)
    np.testing.assert_allclose(programs.native_residual / programs.scale, programs.normalized_residual)
    programs["aligned_cutoff_ratio"] = (programs.full_direction.map({"above": 1, "below": -1})
                                        * programs.normalized_residual / programs.cutoff)
    programs["passes"] = programs.aligned_cutoff_ratio.gt(1)
    pooled = events.set_index(keys, verify_integrity=True)
    ordered = archived_orders.set_index([*keys, "assignment", "half"], verify_integrity=True)
    for row in programs.itertuples():
        key = (row.pair_id, row.program_id)
        field = f"{row.rule}_on_{row.readout}_residual"
        if row.assignment == "pooled":
            published = pooled.loc[key]
            np.testing.assert_allclose(row.observed_shift, published[f"observed_{row.readout}"], atol=1e-10)
            np.testing.assert_allclose(row.expected_shift, published[f"{row.rule}_null_{row.readout}"], atol=1e-10)
        else:
            published = ordered.loc[(*key, row.assignment, row.parent_half)]
        np.testing.assert_allclose(row.normalized_residual, published[field], atol=2e-12, rtol=1e-12)
    grouped = programs.groupby(views, sort=True)
    summary = programs.loc[grouped.aligned_cutoff_ratio.idxmin(), [*views, "rule", "readout", "aligned_cutoff_ratio"]]
    summary = summary.rename(columns={"rule": "limiting_rule", "readout": "limiting_readout",
                                      "aligned_cutoff_ratio": "weakest_aligned_ratio"}).reset_index(drop=True)
    summary["passes"] = summary.weakest_aligned_ratio.gt(1)
    for assignment in ("primary", "swapped"):
        passed = summary.loc[summary.assignment.eq(assignment)].groupby(keys).passes.all().sort_index()
        pd.testing.assert_series_equal(passed, pooled["order_" + assignment].astype(bool).sort_index(), check_names=False)
    if len(programs) != 80 or len(summary) != 20:
        raise ValueError("Expected four borrowed thresholds per event in each of five RNA views.")
    return programs, summary
