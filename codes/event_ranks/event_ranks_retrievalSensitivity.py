import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score


def retrieval_sensitivity(block):
    """Stratify performance without refitting or selecting a different candidate."""
    ids = pd.Index(block["pairs"])
    masks = {f"{n}_parents_seen":block["seen"]==n for n in (0,1,2)}
    if block["screen"]=="Norman":
        masks["without_CEBPA_CEBPE"] = ~ids.str.contains(r"(?:^|\+)CEBP[AE](?:\+|$)")
    else:
        masks["without_MED_family"] = ~ids.str.contains(r"(?:^|_)MED\d")
    rows = []
    for label, mask in masks.items():
        if not mask.any():
            continue
        y = block["labels"][mask].ravel()
        for method, matrix in block["scores"].items():
            s = matrix[mask].ravel()
            rows.append(dict(endpoint=block["endpoint"],split=block["split"],method=method,stratum=label,
                             pairs=mask.sum(), positives=y.sum(), prevalence=y.mean(),
                             average_precision=average_precision_score(y,s) if y.any() else np.nan))
    return rows
