import numpy as np
import pandas as pd

from ..ensemble_parent_features import ensemble_parent_features


def shared_design(frozen, rotation, dataset):
    """Validate the cell and pair budgets, then build identical parent features for every measured assay."""
    for key in ["pair_ids", "folds", "targets", "target_a", "target_b"]:
        np.testing.assert_array_equal(rotation[key], frozen[key])
    programs = pd.Index(frozen["programs"])
    centers = programs.get_indexer(frozen["centers"])
    hidden = np.flatnonzero(~programs.isin(frozen["centers"]))
    n = len(frozen["folds"])
    if (n != {"norman":104, "wessels":136}[dataset] or len(hidden) != 30 or min(centers) < 0
        or set(frozen["folds"]) != {1,2,3,4,5} or not pd.Index(rotation["panels"]).is_unique):
        raise ValueError("Unexpected pair folds or program roster.")
    original = pd.Index(rotation["panels"]).get_loc("original")
    np.testing.assert_array_equal(rotation["half_double_cells"], frozen["half_double_cells"][0])
    np.testing.assert_allclose(rotation["full_single"][:, original], frozen["full_single"][:, centers], atol=1e-10, rtol=0)
    np.testing.assert_allclose(rotation["half_single"][:, :, :, original], frozen["half_single"][:, :, :, centers],
                               atol=1e-10, rtol=0)
    np.testing.assert_allclose(rotation["half_double"][:, :, original],
                               frozen["half_double"][0][:, :, centers], atol=1e-10, rtol=0)
    targets = pd.Index(frozen["targets"])
    a = targets.get_indexer(frozen["target_a"])
    b = targets.get_indexer(frozen["target_b"])
    if min(a.min(), b.min()) < 0:
        raise ValueError("A parent single is missing.")
    full = frozen["full_single"]
    scales = np.maximum(.05, np.sqrt(np.square(full).mean(axis=0)))
    scores = np.concatenate((full[None], frozen["half_single"].reshape(-1, *full.shape))) / scales
    terms = ensemble_parent_features(scores[:, a], scores[:, b])
    own = terms[:, :, hidden]
    common = terms[:, :, centers].reshape(len(scores), n, -1)
    return programs[hidden], own, common, scales[hidden], frozen["half_double"][0][:, :, hidden] / scales[hidden], a, b
