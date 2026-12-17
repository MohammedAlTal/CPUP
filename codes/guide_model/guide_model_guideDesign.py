import numpy as np
import pandas as pd

from ..ensemble_parent_features import ensemble_parent_features
from ..rotation_models.shared_design import shared_design


def guide_design(frozen, rotation, assay):
    """Align two measured assays and three separate-cell RNA references to the same registered pair order."""
    hidden, base, common, scales, _, pa, pb = shared_design(frozen, rotation, "wessels")
    rows = frozen["guide_pair_idx"]
    np.testing.assert_array_equal(assay["guide_pair_idx"], rows)
    np.testing.assert_array_equal(assay["pair_ids"], frozen["pair_ids"][rows])
    np.testing.assert_array_equal(assay["folds"], frozen["folds"][rows])
    np.testing.assert_array_equal(assay["panels"], ["original", "cell_cycle"])
    np.testing.assert_array_equal(assay["scenarios"], ["matched_mixed", "guide_primary", "guide_swapped"])
    if len(set(rows)) != 86 or set(assay["folds"]) != {1, 2, 3, 4, 5}:
        raise ValueError("The registered 86-pair cohort or folds changed.")
    rotation_columns = pd.Index(rotation["panels"]).get_indexer(assay["panels"])
    if min(rotation_columns) < 0:
        raise ValueError("Missing a candidate measured assay.")
    np.testing.assert_array_equal(assay["score_names"], rotation["score_names"][rotation_columns])
    sizes = np.concatenate((frozen["half_double_cells"][0][:, rows][None], frozen["guide_double_cells"]))
    np.testing.assert_array_equal(assay["n_cells"], sizes)
    if sizes[1:].min() < 30:
        raise ValueError("A guide-order measurement is below the frozen cell threshold.")
    views = np.concatenate((frozen["half_double"][0][:, rows][None], frozen["guide_double"]))
    ids = pd.Index(frozen["programs"])
    center = ids.get_indexer(frozen["centers"])
    measured = assay["measured"]
    if measured.shape != (3, 2, 86, 2, 2) or not np.isfinite(measured).all():
        raise ValueError("The two measured scores must be available for every registered guide view.")
    np.testing.assert_allclose(measured[..., 0, :], views[..., center], rtol=0, atol=1e-10)
    np.testing.assert_allclose(measured[0], np.take(rotation["half_double"][:,rows], rotation_columns, axis=2),
                               rtol=0, atol=1e-10)
    full = rotation["full_single"][:, rotation_columns]
    assay_scale = np.maximum(.05, np.sqrt(np.square(full).mean(axis=0)))
    cycle_full = full[:, 1]
    cycle_half = rotation["half_single"][:, :, :, rotation_columns[1]]
    parents = np.concatenate((cycle_full[None], cycle_half.reshape(-1, *cycle_full.shape))) / assay_scale[1]
    cycle = ensemble_parent_features(parents[:, pa[rows]], parents[:, pb[rows]])
    return dict(hidden=hidden, scale=scales, base=base[:,rows], common=common[:,rows],
                assay_scale=assay_scale, cycle_parents=cycle.reshape(len(base), len(rows), -1), measured=measured/assay_scale,
                truth=views[..., ids.get_indexer(hidden)]/scales)
