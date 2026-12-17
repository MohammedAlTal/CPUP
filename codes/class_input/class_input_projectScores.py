import numpy as np
import pandas as pd
from scipy import sparse


def project_scores(gene_shifts, genes, members, ids):
    """Average marker log shifts with frozen weights on the supplied gene and panel axes."""
    gene_index = pd.Index(genes)
    panel_index = pd.Index(ids)
    row = gene_index.get_indexer(members.stable_gene_id)
    col = panel_index.get_indexer(members.program)
    if (row < 0).any() or (col < 0).any() or members.duplicated(["program", "stable_gene_id"]).any():
        raise ValueError("Input weights require distinct registered markers and panels.")
    weights = sparse.csr_matrix((members.weight, (col, row)), shape=(len(ids), len(genes)))
    np.testing.assert_allclose(weights.sum(axis=1), 1, rtol=1e-12)
    flat = gene_shifts.reshape(-1, len(genes))
    return np.asarray(weights @ flat.T).T.reshape(*gene_shifts.shape[:-1], len(ids))
