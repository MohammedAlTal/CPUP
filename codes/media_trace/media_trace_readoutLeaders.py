import pandas as pd


def readout_leaders(markers):
    """Compare the leading pooled marker contributions separately in each rule and RNA readout."""
    pooled = markers.loc[markers.assignment.eq("pooled")].copy()
    columns = ["pair_id", "program_id", "rule", "readout"]
    pooled["aligned"] = pooled.weighted_native * pooled.full_direction.map({"above": 1, "below": -1})
    ordered = pooled.sort_values(["aligned", "wessels_symbol", "stable_gene_id"], ascending=[False, True, True])
    records = []
    for identity, group in ordered.groupby(columns, sort=True):
        top = group.head(3)
        records.append({**dict(zip(columns, identity)), "top_three": ", ".join(top.wessels_symbol),
                        "top_three_absolute_share": top.weighted_native.abs().sum() / group.weighted_native.abs().sum(),
                        "supporting_markers": int(group.aligned.gt(0).sum()), "markers": len(group)})
    return pd.DataFrame(records)
