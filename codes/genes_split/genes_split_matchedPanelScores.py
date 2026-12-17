import numpy as np
from scipy.sparse import csr_matrix


def matched_panel_scores(single_shifts, members, donor_maps):
    """Pool each frozen panel and all its matched assignments over the same single-target measurements."""
    full = np.asarray(single_shifts, dtype=np.float64)
    donors = np.asarray(donor_maps)
    if donors.ndim != 2 or full.ndim != 2 or donors.shape[1] != full.shape[1]:
        raise ValueError("Single-shift and donor-map gene axes must match.")
    panel_names, membership = np.unique(members.panel, return_inverse=True)
    n_panels, n_maps = len(panel_names), len(donors)
    sizes = np.bincount(membership)
    rows = membership[None, :] + n_panels * np.arange(n_maps)[:, None]
    columns = donors[:, members.gene_index.to_numpy()]
    weights = np.broadcast_to(1. / sizes[membership], rows.shape)
    kernel = csr_matrix((weights.ravel(), (rows.ravel(), columns.ravel())),
                        shape=(n_maps * n_panels, full.shape[1]))
    scores = (kernel @ np.ascontiguousarray(full.T)).reshape(n_maps, n_panels, full.shape[0])
    return np.ascontiguousarray(scores.transpose(0, 2, 1))
