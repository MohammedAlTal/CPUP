import numpy as np

from ..knockdown_replication.knockdown_lanes import knockdown_lanes
from ..program_ablation.matched_cpm import matched_cpm


def score_guide_mask(cells, counts, weights, selected, pair_ids):
    """Pool selected cells by lane and project their reference-adjusted log RNA shifts onto frozen gene weights."""
    genes = list(weights.index)
    lanes = knockdown_lanes(cells, counts, genes, selected)
    actual, control = matched_cpm(lanes, genes, "development", "D_control")
    shifts = np.log2(actual.loc[pair_ids] + .05) - np.log2(control.loc[pair_ids] + .05)
    return shifts.to_numpy() @ weights.to_numpy()
