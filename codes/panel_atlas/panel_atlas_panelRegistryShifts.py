import numpy as np
import pandas as pd
from scipy import sparse

from .lane_matched_gene_shifts import lane_matched_gene_shifts
from .response_half_mask import response_half_mask


def panel_registry_shifts(cells: pd.DataFrame, counts: sparse.csr_matrix, genes: pd.Index) -> tuple[pd.Index, np.ndarray]:
    """Pool sparse counts within lanes and apply the v1 score to whole cells and each original cell split."""
    blocks = cells.groupby(["condition_role", "condition", "gemgroup"], sort=True).indices.values()
    masks = [np.ones(len(cells), dtype=bool)]
    for seed in range(4500, 4510):
        half = response_half_mask(len(cells), blocks, seed)
        masks.extend([half, ~half])
    shifts = []
    keys = ["condition_role", "condition", "gemgroup"]
    for mask in masks:
        groups = cells.loc[mask].groupby(keys, sort=True)
        pooled = groups.library_umis.sum().reset_index()
        membership = sparse.csr_matrix(
            (np.ones(mask.sum(), dtype=np.int32), (groups.ngroup().to_numpy(), np.flatnonzero(mask))),
            shape=(len(pooled), len(cells)),
        )
        umis = pd.DataFrame((membership @ counts).toarray(), columns=genes)
        effects, _, _, _ = lane_matched_gene_shifts(pd.concat([pooled, umis], axis=1), list(genes))
        shifts.append(effects.to_numpy())
    return effects.index, np.stack(shifts)
