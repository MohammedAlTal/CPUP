import numpy as np
import pandas as pd


def lane_matched_gene_shifts(
    cells: pd.DataFrame, markers: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Compare pooled target CPM with lane-specific S-control CPM weighted by each target's library sizes."""
    singles = cells.loc[cells["condition_role"].eq("single")]
    controls = cells.loc[cells["condition_role"].eq("S_control")]
    columns = ["library_umis", *markers]
    target_pools = singles.groupby("condition", sort=True)[columns].sum()
    control_pools = controls.groupby("gemgroup", sort=True)[columns].sum()
    target_libraries = singles.groupby(["condition", "gemgroup"])["library_umis"].sum().unstack(fill_value=0)
    if target_pools.empty or control_pools.empty:
        raise ValueError("Both singles and S controls are required to compute a response.")
    missing = target_libraries.columns.difference(control_pools.index)
    if not missing.empty:
        raise ValueError(f"No S-control reference for contributing lanes: {missing.tolist()}")

    target_cpm = target_pools[markers].div(target_pools["library_umis"], axis=0) * 1_000_000
    lane_cpm = control_pools[markers].div(control_pools["library_umis"], axis=0) * 1_000_000
    weights = target_libraries.div(target_pools["library_umis"], axis=0)
    reference_cpm = weights.dot(lane_cpm.loc[weights.columns])
    shifts = np.log2(target_cpm + 0.05) - np.log2(reference_cpm + 0.05)
    sampling = pd.DataFrame({
        "n_cells": singles.groupby("condition").size(), "library_umis": target_pools["library_umis"],
    })
    for table in (shifts, target_cpm, reference_cpm, sampling):
        table.index.name = "target"
    return shifts, target_cpm, reference_cpm, sampling
