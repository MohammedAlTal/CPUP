import numpy as np
import pandas as pd

from ..addition_scales.condition_marker_cpm import condition_marker_cpm
from ..knockdown_replication.knockdown_lanes import knockdown_lanes


def observe_view(cells, counts, genes, keep, pairs, original, weights, scales, archived):
    """Score native RNA shifts and reconstruct the prior standardized log-on-log residual on unmasked markers."""
    pooled = knockdown_lanes(cells, counts, genes, keep)
    cpm = condition_marker_cpm(pooled, list(genes))
    index = pd.Index(cpm["double_conditions"]).get_indexer(pairs.pair_id)
    parents = pd.Index(cpm["single_conditions"])
    a, b = parents.get_indexer(pairs.target_a), parents.get_indexer(pairs.target_b)
    if min(index.min(), a.min(), b.min()) < 0:
        raise ValueError("Missing registered pair or single in partition.")
    ref = cpm["double_ref_cpm"][index]
    double = np.log2(cpm["double_cpm"][index] + .05) - np.log2(ref + .05)
    singles = np.log2(cpm["single_cpm"] + .05) - np.log2(cpm["single_ref_cpm"] + .05)
    expected = np.maximum((ref + .05) * np.exp2(singles[a] + singles[b]) - .05, 0)
    residual = (double - (np.log2(expected + .05) - np.log2(ref + .05))) @ original / scales
    matrix = archived.pivot(index="pair_id", columns="program_id", values="log_on_log_residual")
    delta = float(np.max(np.abs(residual - matrix.loc[pairs.pair_id, original.columns].to_numpy())))
    if delta > 1e-10:
        raise ValueError(f"Native count reconstruction differs from source residuals: {delta:g}.")
    n_cells = cells.loc[keep & cells.condition_role.eq("development")].groupby("condition").size().loc[pairs.pair_id]
    return double @ weights.to_numpy(), n_cells.to_numpy(), delta
