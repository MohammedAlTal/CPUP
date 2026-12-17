import numpy as np
import pandas as pd

from .crossed_replication import crossed_replication


def comparative_links(halves, orders, links):
    """Compare the 29 signed reference links across the full cohort, matched subsets and guide orders."""
    key = ["program_a", "program_b"]
    all_links = links[key + ["sign", "weight", "n_repeated_splits"]].rename(
        columns={"sign": "norman_sign", "weight": "norman_weight", "n_repeated_splits": "norman_supporting_splits"})
    if all_links.duplicated(key).any() or not all_links.norman_sign.isin(["positive", "negative"]).all():
        raise ValueError("Each proposed link must have a distinct pair and one Norman sign.")
    all_links["norman_eligible_pairs"] = 104
    evidence, diagnostics = [], []
    subset = halves.loc[halves.pair_id.isin(orders.pair_id.unique())]
    checks = [("wessels", halves, 8), ("mixed86", subset, 8),
              ("order", orders.loc[orders.assignment.eq("primary")], 1),
              ("swapped_order", orders.loc[orders.assignment.eq("swapped")], 1)]
    for label, measurements, required in checks:
        crosses, self_rho = crossed_replication(measurements, links, label)
        diagnostics.append(self_rho)
        crosses = crosses.merge(all_links[key + ["norman_sign"]], on=key, validate="many_to_one")
        orientation = crosses.norman_sign.map({"positive": 1, "negative": -1})
        aligned = crosses[["rho_ab", "rho_ba"]].mul(orientation, axis=0)
        crosses["min_aligned_rho"] = aligned.min(axis=1, skipna=False)
        crosses["max_aligned_rho"] = aligned.max(axis=1, skipna=False)
        evidence.append(crosses)
        per_split = crosses.groupby(key + ["seed"]).agg(
            n=("min_aligned_rho", "count"), lo=("min_aligned_rho", "min"), hi=("max_aligned_rho", "max"))
        if not crosses.groupby(key + ["seed"]).size().eq(4).all():
            raise ValueError("Incomplete crossed evidence for a frozen link.")
        per_split.loc[per_split.n.ne(4), ["lo", "hi"]] = np.nan
        per_split["support"] = per_split.lo.ge(.35)
        reference = per_split.xs(4500, level="seed").copy()
        reference["supporting_splits"] = per_split.support.groupby(key).sum()
        reference["repeated"] = reference.support & reference.supporting_splits.ge(required)
        reference["status"] = np.select(
            [reference.repeated, reference.n.ne(4), reference.support, reference.hi.le(-.35), reference.hi.lt(0),
             reference.lo.le(0)],
            ["repeated", "undefined_correlation", "insufficient_split_recurrence", "strong_opposite_direction",
             "opposite_below_threshold", "inconsistent_direction"], default="same_direction_below_threshold")
        reference = reference.rename(columns={"lo": "min_aligned_rho", "hi": "max_aligned_rho"})
        reference["eligible_pairs"] = measurements.pair_id.nunique()
        fields = ["repeated", "status", "supporting_splits", "min_aligned_rho", "max_aligned_rho", "eligible_pairs"]
        all_links = all_links.merge(reference[fields].add_prefix(label+"_"), on=key, validate="one_to_one")
    ordered = all_links.sort_values(["wessels_repeated", "wessels_min_aligned_rho", *key],
                                    ascending=[False, False, True, True])
    return ordered, pd.concat(evidence, ignore_index=True), pd.concat(diagnostics, ignore_index=True)
