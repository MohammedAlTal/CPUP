from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csr_matrix, vstack


def sherlock_extract(path: Path):
    """Match the lab’s abundance filter, per-cell log₂ transformation and mean control subtraction."""
    with h5py.File(path, "r") as f:
        counts = f["layers/counts"]
        names = f["obs/__categories/perturbation_name"].asstr()[:]
        ids = f["obs/perturbation_name"][:]
        genes = f["var/gene_symbols"].asstr()[:]
        n, m = counts.attrs["shape"]
        if (n, m) != (111255, 19018) or len(names) != 237 or ids.min() < 0:
            raise ValueError("Unexpected SHERLOCK Norman data release.")
        targets = {g for s in names if s != "control" for g in s.split("+")}
        totals = np.zeros(m)
        for i in range(0, len(counts["data"]), 8_000_000):
            part = slice(i, i + 8_000_000)
            totals += np.bincount(counts["indices"][part], weights=counts["data"][part], minlength=m)
        keep = (totals / n > .5) | np.isin(genes, list(targets))
        if keep.sum() != 3270 or (totals / n > .5).sum() != 3190:
            raise ValueError("The 3,270-gene SHERLOCK endpoint has changed.")
        pointers = counts["indptr"][:]
        blocks = []
        for i in range(0, n, 4096):
            p = pointers[i:i + 4097]
            part = slice(p[0], p[-1])
            raw = csr_matrix((counts["data"][part], counts["indices"][part], p - p[0]),
                             shape=(len(p) - 1, m))
            blocks.append(raw[:, keep])
    filtered = vstack(blocks, format="csr")
    del blocks
    means = []
    for index in range(len(names)):
        rows = filtered[ids == index].toarray()
        library = rows.sum(axis=1, keepdims=True)
        if len(rows) == 0 or np.any(library <= 0):
            raise ValueError("Empty condition or cell after the published filter.")
        means.append(np.log2(1e4 * rows / library + 1).mean(axis=0))
    means = np.stack(means)
    control = names.tolist().index("control")
    return {"labels": names.astype(str), "genes": genes[keep].astype(str), "n_cells": np.bincount(ids),
            "effects": means - means[control]}
