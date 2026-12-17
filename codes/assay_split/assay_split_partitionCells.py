from hashlib import sha256

import numpy as np

from ..response_half_mask import response_half_mask


GROUPS = ["condition_role", "condition", "gemgroup"]
SEEDS = tuple(range(4480, 4490))


def partition_cells(cells, controls_receipt, split_receipt):
    """Encode ten lane-stratified half assignments in ten bits and verify the original split."""
    cells = cells.sort_values("barcode", ignore_index=True)
    for role, group in cells.groupby("condition_role"):
        entry = {"n_cells": len(group), "barcode_sha256": sha256("".join(group.barcode + "\n").encode()).hexdigest()}
        if entry != controls_receipt[role]:
            raise ValueError(f"{role} differs from the permitted Norman development cell pool.")
    blocks = cells.groupby(GROUPS, sort=True).indices.values()
    patterns = np.zeros(len(cells), dtype=np.uint16)
    partitions = {}
    for bit, seed in enumerate(SEEDS):
        mask = response_half_mask(len(cells), blocks, seed)
        patterns |= mask.astype(np.uint16) << bit
        partitions[str(seed)] = {}
        for half, keep in (("A", mask), ("B", ~mask)):
            part = cells.loc[keep]
            partitions[str(seed)][half] = {
                "cell_counts": part.condition_role.value_counts().to_dict(),
                "sorted_barcodes_sha256": sha256("".join(part.barcode + "\n").encode()).hexdigest(),
            }
    if partitions["4480"] != split_receipt:
        raise ValueError("Seed 4480 differs from the previously archived half-cell partition.")
    return cells.assign(split_pattern=patterns), partitions
