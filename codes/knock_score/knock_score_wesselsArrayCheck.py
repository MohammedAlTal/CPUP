import pandas as pd

from .lane_matched_gene_shifts import lane_matched_gene_shifts


def wessels_array_check(cells, panels):
    """Compare the two observed array orientations within a pair using a common D reference."""
    treated = cells.loc[cells.pool.eq("double")].copy()
    counts = treated.groupby(["condition", "guide_identity"]).size().rename("n").reset_index()
    counts["order"] = counts.groupby("condition").cumcount()
    if counts.order.max() != 1:
        raise ValueError("Unexpected Wessels array versions.")
    support = counts.pivot(index="condition", columns="order", values="n").fillna(0).astype(int)
    support.columns = ["array_1_n", "array_2_n"]
    support["used"] = support.min(axis=1).ge(30)
    ref = cells.loc[cells.pool.eq("D")].assign(condition_role="S_control")
    treated = treated.assign(condition_role="single", condition=treated.guide_identity)
    shifts, *_ = lane_matched_gene_shifts(pd.concat([treated, ref]), sum(panels.values(), []))
    for order in (0, 1):
        names = counts.loc[counts.order.eq(order)].set_index("condition").guide_identity
        support[f"array_{order+1}"] = names
        for panel, genes in panels.items():
            support[f"{panel}_{order+1}"] = names.map(shifts[genes].mean(axis=1))
    both = support.loc[support.used]
    stats = [{"panel_id": p, "pairs": len(both), "spearman": both[p+"_1"].corr(both[p+"_2"], method="spearman"),
              "mean_absolute_difference": (both[p+"_1"]-both[p+"_2"]).abs().mean()} for p in panels]
    return support.reset_index(), pd.DataFrame(stats)
