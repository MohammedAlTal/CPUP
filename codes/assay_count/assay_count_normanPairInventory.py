import numpy as np
import pandas as pd


def norman_pair_inventory(cells: pd.DataFrame, libraries: np.ndarray) -> tuple[pd.DataFrame, pd.Series]:
    """Count support for each observed pair and its two single activations, then apply the 30-cell rule."""
    if len(libraries) != len(cells) or np.any(libraries < 0):
        raise ValueError("Library totals must be nonnegative and aligned with the barcode rows.")
    usable = cells["guide_pass"] & (libraries > 0)
    is_single = cells["target_a"].notna() & cells["target_b"].isna()
    all_singles = sorted(cells.loc[is_single, "target_a"].unique())
    single_counts = cells.loc[usable & is_single].groupby("target_a").size().reindex(all_singles, fill_value=0)
    doubles = cells.loc[cells["target_b"].notna()]
    retained = doubles.loc[usable.reindex(doubles.index)]
    if retained["gemgroup"].isna().any():
        raise ValueError("A retained paired cell lacks a technical lane.")
    keys = ["target_a", "target_b"]
    assigned = doubles.groupby(keys, sort=True)
    retained_groups = retained.groupby(keys, sort=True)
    inventory = assigned.size().rename("assigned_cells").to_frame()
    inventory["guide_qc_cells"] = assigned["guide_pass"].sum().astype(int)
    inventory["n_cells"] = retained_groups.size().reindex(inventory.index, fill_value=0)
    inventory["n_guide_identities"] = assigned["guide_identity"].nunique()
    inventory["guide_identities"] = assigned["guide_identity"].agg(lambda values: " | ".join(sorted(set(values))))
    inventory["n_lanes"] = retained_groups["gemgroup"].nunique().reindex(inventory.index, fill_value=0)
    lanes = retained_groups["gemgroup"].agg(lambda values: ",".join(map(str, sorted(set(values)))))
    inventory["lanes"] = lanes.reindex(inventory.index, fill_value="")
    pairs = inventory.reset_index()
    pairs["single_a_cells"] = pairs["target_a"].map(single_counts).fillna(0).astype(int)
    pairs["single_b_cells"] = pairs["target_b"].map(single_counts).fillna(0).astype(int)
    reasons = []
    for row in pairs.itertuples(index=False):
        failures = []
        if row.target_a == row.target_b:
            failures.append("Both slots target the same gene")
        if row.n_cells < 30:
            failures.append("Pair has fewer than 30 retained cells")
        if row.single_a_cells < 30:
            failures.append(f"{row.target_a} single has fewer than 30 retained cells")
        if row.single_b_cells < 30:
            failures.append(f"{row.target_b} single has fewer than 30 retained cells")
        reasons.append(" | ".join(failures))
    pairs["exclusion_reason"] = reasons
    pairs["eligible"] = pairs["exclusion_reason"].eq("")
    return pairs, single_counts
