import numpy as np
import pandas as pd

from ..ensemble_parent_features import ensemble_parent_features


def transfer_features(data, scale, assay_scale):
    """Construct symmetric parent features and the two separately measured panels in chosen single-RNA units."""
    targets = pd.Index(data["targets"])
    a, b = (targets.get_indexer(data[key]) for key in ("target_a", "target_b"))
    ids = pd.Index(data["programs"])
    center, hidden = ids.get_indexer(data["centers"]), ids.get_indexer(data["hidden"])
    if min(a.min(), b.min(), center.min(), hidden.min()) < 0:
        raise ValueError("Missing a parent single measurement or fixed RNA program.")
    parent = data["full_single"][None]
    if "half_single" in data:
        parent = np.concatenate((parent, data["half_single"].reshape(-1, *data["full_single"].shape)))
    scaled = parent / scale
    terms = ensemble_parent_features(scaled[:,a], scaled[:,b])
    own = terms[:,:,hidden]
    common = terms[:,:,center].reshape(len(parent), len(a), -1)
    measured = data["measured"] / assay_scale
    return own, common, measured, scale[hidden]
