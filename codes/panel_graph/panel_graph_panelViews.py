import numpy as np
import pandas as pd

from ..ensemble_parent_features import ensemble_parent_features
from ..family_models.feature_block import feature_block


def panel_views(data):
    """Construct both fixed measured-panel orientations and the independent half residuals used for links."""
    programs = pd.Index(data["programs"])
    targets = pd.Index(data["targets"])
    centers = programs.get_indexer(data["centers"])
    hidden = np.flatnonzero(~programs.isin(data["centers"]))
    a, b = targets.get_indexer(data["target_a"]), targets.get_indexer(data["target_b"])
    if len(hidden) != 30 or len(centers) != 2 or min(a.min(), b.min(), centers.min()) < 0:
        raise ValueError("Unable to align the frozen parents or two central and 30 hidden scores.")
    full = data["full_single"]
    scale = np.maximum(.05, np.sqrt(np.square(full).mean(axis=0)))
    parents = np.concatenate((full[None], data["half_single"].reshape(-1, *full.shape))) / scale
    terms = ensemble_parent_features(parents[:, a], parents[:, b])
    own = terms[:, :, hidden]
    common = terms[:, :, centers].reshape(len(parents), len(a), -1)
    doubles = data["half_double"][0]
    x, y = [], []
    for side in range(2):
        measured = doubles[side][:, centers] / scale[centers]
        extras = np.concatenate((common, np.broadcast_to(measured, (len(parents), *measured.shape))), axis=-1)
        x.append(feature_block(own, extras))
        y.append(doubles[1-side][:, hidden] / scale[hidden])
    halves = data["half_single"][0]
    residual = (doubles - halves[:, a] - halves[:, b])[:, :, hidden]
    if not all(np.isfinite(array).all() for array in [*x, *y, residual]):
        raise ValueError("Nonfinite graph-model feature or outcome.")
    return programs[hidden], scale[hidden], x, y, residual
