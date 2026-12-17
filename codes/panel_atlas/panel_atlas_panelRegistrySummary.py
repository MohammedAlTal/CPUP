from itertools import combinations
import json
from pathlib import Path

import pandas as pd


def panel_registry_summary(registry: pd.DataFrame, context: Path, panels: list[dict]) -> dict[str, pd.DataFrame]:
    """Check reported marker counts, HTML manual entries, frozen roles and the scope of each validation flag."""
    if registry.duplicated(["dataset", "family", "program"]).any():
        raise ValueError("Duplicate dataset, family and program keys.")
    data = registry.copy()
    data["members"] = data.genes.str.split(";").map(frozenset)
    if (data.members.str.len().ne(data.n_genes) | data.n_genes.lt(4) |
            data.genes.str.count(";").add(1).ne(data.n_genes) | data.genes.str.contains(r"^;|;$|;;|\s")).any():
        raise ValueError("Invalid marker count, blank or repeated gene in panel registry.")
    if not data.usable.equals(data["flags"].eq("")):
        raise ValueError("Reported usability and flags disagree.")
    # Decode the manual table as data without running the supplied page's JavaScript.
    html_rows, _ = json.JSONDecoder().raw_decode(context.read_text().split("var AROWS = ", 1)[1])
    manual = data.loc[data.family.eq("A_manual")].set_index(["dataset", "program"])
    listed = {}
    for name, rows in html_rows.items():
        dataset = "combosciplex" if name == "combo" else name
        for program, _, size, _, passed, _ in rows:
            if passed >= 0:
                listed[dataset, program] = (size, bool(passed))
    if listed != {key: (row.n_genes, row.usable) for key, row in manual.iterrows()}:
        raise ValueError("Manual CSV and HTML entries disagree.")
    matches = []
    for panel in panels:
        row = manual.loc[("norman", panel["id"])]
        matches.append({"program": panel["id"], "v1_role": panel["role"], "v1_aggregation": panel["aggregation"],
                        "exact_members": set(panel["markers"]) == row.members, "reported_usable": row.usable,
                        "top_cpm_share": row.top_gene_cpm_share, "control_coherence_p": row.coherence_p,
                        "gene_half_r": row.split_half_r, "flags": row["flags"]})
    control_flags = ("one gene dominates", "gene expression levels", "genes not more correlated", "score driven by lane")
    response_flags = ("gene halves disagree", "barely responds")
    labels = data["flags"].str.split("; ").explode()
    if not labels.str.startswith((*control_flags, *response_flags)).where(labels.ne(""), True).all():
        raise ValueError("Unrecognized panel flag. Check the control and response categories.")
    data["control_clear"] = ~labels.str.startswith(control_flags).groupby(level=0).any()
    data["response_flag"] = labels.str.startswith(response_flags).groupby(level=0).any()
    data["poor_fit"] = data.flagged_poor_fit.ne("")
    data["usable_with_poor_fit"] = data.usable & data.poor_fit
    data["lane_missing"] = data.lane_var_share.eq("")
    counts = data.groupby(["dataset", "family"]).agg(
        panels=("program", "size"), reported_usable=("usable", "sum"), no_recorded_control_flag=("control_clear", "sum"),
        response_flags=("response_flag", "sum"), gene_review_flags=("poor_fit", "sum"),
        usable_with_gene_review_flags=("usable_with_poor_fit", "sum"), missing_lane_stat=("lane_missing", "sum"),
        conditions=("n_conditions", "first"),
    ).reset_index()
    summaries = []
    for dataset, block in data.groupby("dataset"):
        if block.n_conditions.nunique() != 1:
            raise ValueError(f"Inconsistent reported condition counts for {dataset}.")
        for scope, subset in (("all", block), ("reported_usable", block[block.usable])):
            regulons = subset.loc[subset.family.eq("C_collectri"), "program"].str.rsplit("_", n=1, expand=True)
            if not regulons[1].isin(["up", "down"]).all():
                raise ValueError("CollecTRI direction missing from program name.")
            shared = 0
            high_overlap = 0
            for left, right in combinations(subset.members, 2):
                intersection = len(left & right)
                shared += intersection > 0
                high_overlap += 3 * intersection >= len(left) + len(right)  # Jaccard >= 0.5
            summaries.append({"dataset": dataset, "scope": scope, "panels": len(subset),
                              "unique_marker_sets": subset.members.nunique(), "panel_pairs": len(subset)*(len(subset)-1)//2,
                              "share_any_gene": shared, "jaccard_at_least_half": high_overlap,
                              "tf_up_sets": regulons[1].eq("up").sum(), "tf_down_sets": regulons[1].eq("down").sum(),
                              "tf_with_both_signs": regulons[0].duplicated().sum()})
    return {"family-counts": counts, "v1-correspondence": pd.DataFrame(matches),
            "overlap-and-signs": pd.DataFrame(summaries)}
