import numpy as np
import pandas as pd

from ..family_models.fit_parent_components import fit_parent_components


def family_components(root, dataset, targets, a, b, folds, subsets):
    """Fit the previously leading family’s three PCs on the parent targets of each training scope."""
    name = {"norman": "E_coresponse", "wessels": "D_nmf"}[dataset]
    with np.load(root / "results/family_inputs" / (dataset + ".npz"), allow_pickle=False) as archive:
        rows = pd.Index(archive["targets"]).get_indexer(targets)
        if len(set(rows)) != len(rows) or (rows < 0).any():
            raise ValueError("Cannot align family predictors to the frozen parent target order.")
        selected = archive["masked_families"] == name
        full = archive["full_masked"][rows][:, selected].astype(float)
        halves = archive["half_masked"][:, :, rows][:, :, :, selected].astype(float)
    scopes = {}
    for omitted in subsets:
        train = ~np.isin(folds, omitted)
        parents = np.unique(np.concatenate((a[train], b[train])))
        scopes[omitted], _ = fit_parent_components(full, halves, parents, a, b)
    return scopes
