from importlib.metadata import version

import numpy as np
import pandas as pd
from anndata import AnnData
from pyucell.scoring import compute_ucell_scores
from scipy import sparse


def score_pca_cells(counts: sparse.csr_matrix, cells: pd.DataFrame,
                    genes: pd.DataFrame, panels: dict[str, list[str]]) -> pd.DataFrame:
    """Score the fixed markers against all shared genes using the prespecified CPU UCell ranks."""
    if version("pyucell") != "0.8.0":
        raise ValueError("Install pyucell==0.8.0 for the fixed scoring implementation.")
    adata = AnnData(X=counts, obs=pd.DataFrame(index=cells.barcode),
                    var=pd.DataFrame(index=genes.symbol))
    compute_ucell_scores(adata, panels, max_rank=1500, ties_method="average", chunk_size=128,
                         suffix="", n_jobs=1, device="cpu")
    scores = adata.obs[list(panels)].copy().reset_index(drop=True)
    if (not np.isfinite(scores.to_numpy()).all() or scores.min().min() < 0 or scores.max().max() > 1):
        raise ValueError("All four UCell scores must be finite and lie between zero and one.")
    return scores
