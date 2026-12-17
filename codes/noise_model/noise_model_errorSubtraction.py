import numpy as np
import pandas as pd

from .departure_programs import PROGRAMS
from .departure_rho import departure_rho


def error_subtraction(root):
    """Isolate the agreement introduced by using the same parent estimate in two residuals."""
    markers = pd.read_csv(root/"results/residual_networks/markers.csv").dropna(subset=["program"])
    with np.load(root/"data/program-panels/thp1-review-v1/retrieval.npz",allow_pickle=False) as z:
        keep = z["support"].min(1)>=30
        w = np.zeros((len(z["genes"]),len(PROGRAMS)))
        for j,name in enumerate(PROGRAMS.values()):
            idx = pd.Index(z["genes"]).get_indexer(markers[markers.program.eq(name)].symbol)
            if idx.min()<0:
                raise ValueError("A marker was not measured.")
            w[idx,j] = 1/len(idx)
        a,b = [z["orientation_"+str(h)][keep] @ w for h in [1,2]]
        u,v = [z[m][z["parents"][keep]].sum(axis=1) @ w for m in ("singles","corroboration_singles")]
    pooled = (u+v)/2
    views = dict(doubles=(a,b),singles=(u,v),reuse_first=(a-u,b-u),reuse_second=(a-v,b-v),
                 reuse_mean=(a-pooled,b-pooled),separate=(a-u,b-v))
    return pd.DataFrame(dict(program=list(PROGRAMS.values()),
                        **{k:np.diag(departure_rho(x,y)) for k,(x,y) in views.items()}))
