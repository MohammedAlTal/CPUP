import numpy as np
import pandas as pd
from scipy import sparse


def knockdown_lanes(cells, counts, genes, selected):
    """Sum marker and endogenous-library counts by condition and lane using the selected cells."""
    groups = cells.loc[selected].groupby(["condition_role", "condition", "gemgroup"], sort=True)
    pooled = groups.library_umis.sum().reset_index()
    membership = sparse.csr_matrix((np.ones(selected.sum(), dtype=np.int64),
                                   (groups.ngroup().to_numpy(), np.flatnonzero(selected))),
                                   shape=(len(pooled), len(cells)))
    marker_totals = pd.DataFrame((membership @ counts).toarray(), columns=genes)
    if int(pooled.library_umis.sum()) != int(cells.loc[selected, "library_umis"].sum()):
        raise ValueError("Lane pooling lost selected libraries.")
    return pd.concat([pooled, marker_totals], axis=1)
