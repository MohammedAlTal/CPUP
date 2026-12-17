from hashlib import sha256

import pandas as pd

from ..program_repeatability.score_cell_half import score_cell_half
from ..response_half_mask import response_half_mask
from .knockdown_lanes import knockdown_lanes


def knockdown_partitions(cells, counts, genes, markers, endpoints, pairs, scales, order_counts, columns):
    """Score disjoint parent/control partitions and the fixed reversed guide arrays."""
    subset = pairs.loc[pairs.pair_id.isin(order_counts.index[order_counts.min(axis=1) >= 30])]
    is_double = cells.condition_role.eq("development").to_numpy()
    order_subset = cells.condition.isin(subset.pair_id).to_numpy()
    blocks = list(cells.groupby(["condition_role", "condition", "construct", "gemgroup"], sort=True).indices.values())
    receipts, half_records, order_records = {}, [], []
    for seed in range(4500, 4510):
        mask = response_half_mask(len(cells), blocks, seed)
        for side, first, order_num in (("A", mask, 1), ("B", ~mask, 2)):
            part = cells.loc[first]
            receipts[f"{seed}-{side}"] = {
                "sorted_barcode_sha256": sha256("".join(part.barcode + "\n").encode()).hexdigest(),
                "cell_counts": part.condition_role.value_counts().to_dict()}
            lanes = knockdown_lanes(cells, counts, genes, first)
            scores = score_cell_half(lanes, markers, endpoints, pairs, scales)
            half_records.append(scores[columns].assign(seed=seed, half=side))
            if seed != 4500:
                continue
            for assignment, order in [("primary", order_num), ("swapped", 3 - order_num)]:
                retained = (~is_double & first) | (is_double & order_subset & cells.order.eq(order).to_numpy())
                lanes = knockdown_lanes(cells, counts, genes, retained)
                scores = score_cell_half(lanes, markers, endpoints, subset, scales)
                order_records.append(scores[columns].assign(seed=seed, assignment=assignment, half=side))
    return pd.concat(half_records, ignore_index=True), pd.concat(order_records, ignore_index=True), receipts
