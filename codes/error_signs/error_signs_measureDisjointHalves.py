import hashlib

import h5py
import numpy as np
import pandas as pd

from ..program_ablation.allowed_cells import allowed_cells
from ..program_ablation.response_shifts import response_shifts
from ..program_ablation.selected_lane_counts import selected_lane_counts
from ..response_half_mask import response_half_mask


def measure_disjoint_halves(root, h5ad, markers, seed):
    """Split eligible cells within condition and lane and score each half against its own controls."""
    cells, _ = allowed_cells(root)
    cells = cells.sort_values("barcode", ignore_index=True)
    keys = ["condition_role", "condition", "gemgroup"]
    blocks = cells.groupby(keys, sort=True).indices.values()
    mask = response_half_mask(len(cells), blocks, seed)
    weights = markers.pivot(index="stable_gene_id", columns="program_id", values="weight").fillna(0)
    genes = list(weights.index)
    np.testing.assert_allclose(weights.sum(), 1)
    halves, counts, receipts = {}, [], {}
    with h5py.File(h5ad, "r") as handle:
        for half, keep in [("A", mask), ("B", ~mask)]:
            part = cells.loc[keep]
            pooled = selected_lane_counts(handle, part, markers)
            halves[half] = pooled
            counts.append(pooled)
            receipts[half] = {
                "cell_counts": part.condition_role.value_counts().to_dict(),
                "sorted_barcodes_sha256": hashlib.sha256("".join(part.barcode + "\n").encode()).hexdigest(),
            }
    halves["full"] = pd.concat(counts, ignore_index=True).groupby(keys, as_index=False).sum()
    singles, doubles = {}, {}
    for half, pooled in halves.items():
        singles[half] = response_shifts(pooled, genes, "single", "S_control").dot(weights)
        doubles[half] = response_shifts(pooled, genes, "development", "D_control").dot(weights)
        if len(singles[half]) != 105 or len(doubles[half]) != 104:
            raise ValueError("Each cell subset must cover the 105 singles and 104 development pairs.")
    return singles, doubles, receipts
