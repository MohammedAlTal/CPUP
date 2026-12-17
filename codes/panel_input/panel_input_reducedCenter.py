import numpy as np

from ..family_inputs.condition_shifts import condition_shifts
from ..response_half_mask import response_half_mask


def reduced_center(cells, counts, selected, pairs, center_weights, seed, strata):
    """Halve each input's treated-cell count again and keep its entire original D-control reference."""
    candidates = cells.loc[selected & cells.condition_role.eq("development")]
    positions = candidates.index.to_numpy()
    blocks = list(candidates.groupby(strata, sort=True).indices.values())
    within = response_half_mask(len(positions), blocks, seed)
    chosen = positions[within]
    reduced = np.zeros(len(cells), dtype=bool)
    reduced[chosen] = True
    reduced |= selected & cells.condition_role.eq("D_control").to_numpy()
    keys, gene_shifts = condition_shifts(cells, counts, reduced, "development", "D_control")
    ids = keys.get_indexer(pairs.pair_id)
    if (ids < 0).any() or (reduced & ~selected).any():
        raise ValueError("Reduced center lost an entire pair or used new cells.")
    measured = cells.iloc[chosen].groupby("condition").size().reindex(pairs.pair_id).to_numpy()
    return (gene_shifts[ids] @ center_weights), measured, reduced
