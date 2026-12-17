import numpy as np

from ..program_ablation.matched_cpm import matched_cpm


def condition_marker_cpm(pooled, genes):
    """Compute marker CPM for each condition and the same pool's lane-matched controls."""
    archive = {"stable_gene_ids": np.asarray(genes, dtype=str)}
    for prefix, treatment, control in [("single", "single", "S_control"), ("double", "development", "D_control")]:
        actual, reference = matched_cpm(pooled, genes, treatment, control)
        archive[prefix + "_conditions"] = actual.index.to_numpy(dtype=str)
        archive[prefix + "_cpm"] = actual.to_numpy()
        archive[prefix + "_ref_cpm"] = reference.to_numpy()
    return archive
