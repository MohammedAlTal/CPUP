from hashlib import sha256

import h5py

from ..program_ablation.allowed_cells import allowed_cells
from ..program_ablation.selected_lane_counts import selected_lane_counts
from .condition_marker_cpm import condition_marker_cpm


def extract_marker_cpm(root, h5ad, markers, selection):
    """Verify allowed cell pools, pool marker counts, and save condition-specific control references."""
    cells, _ = allowed_cells(root)
    for role, group in cells.groupby("condition_role"):
        barcode_hash = sha256("".join(sorted(group.barcode + "\n")).encode()).hexdigest()
        if selection["selected_cells"][role] != {"n_cells": len(group), "barcode_sha256": barcode_hash}:
            raise ValueError(f"The frozen {role} barcode pool changed.")
    with h5py.File(h5ad, "r") as handle:
        pooled = selected_lane_counts(handle, cells, markers)
    pooled_hash = sha256(pooled.to_csv(index=False).encode()).hexdigest()
    if pooled_hash != selection["condition_lane_counts_sha256"]:
        raise ValueError("Marker counts or lane library totals differ from the frozen development release.")
    genes = sorted(markers.stable_gene_id.unique())
    return condition_marker_cpm(pooled, genes)
