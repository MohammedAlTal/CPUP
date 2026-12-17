from hashlib import sha256

import numpy as np
import pandas as pd

from ..assign_control_pools import assign_control_pools
from ..norman_release import GEO_FILES
from ..read_norman_metadata import read_norman_metadata


def historical_cells(handle, geo, manifest, pairs):
    """Select the frozen 27 test conditions and T controls by metadata before reading their RNA rows."""
    names = {k: geo / filename for k, (filename, _) in GEO_FILES.items() if k != "matrix"}
    for role, path in names.items():
        if sha256(path.read_bytes()).hexdigest() != manifest["source_files"][role]["sha256"]:
            raise ValueError(f"Frozen Norman metadata disagree for {role}.")
    _, meta = read_norman_metadata(names)
    axis = pd.Index(np.char.decode(handle["obs"].fields("index")[:].astype("S"), "utf-8"))
    # A zero-length CSR row has no observed RNA and was ineligible in the original split.
    ptr = handle["X/indptr"][:]
    row = pd.Series(axis.get_indexer(meta.barcode), index=meta.index)
    positive = row.ge(0)
    positive.loc[positive] = np.diff(ptr)[row[positive].to_numpy()] > 0
    controls = assign_control_pools(meta, positive.to_numpy(dtype=int)).eq("T")
    ref = meta.loc[controls, "barcode"].sort_values()
    evidence = {"n_cells": len(ref), "barcode_sha256": sha256("".join(ref + "\n").encode()).hexdigest()}
    if evidence != manifest["control_pools"]["T"]:
        raise ValueError("T-control membership differs from the frozen Norman split.")
    id_pairs = meta.target_a + "+" + meta.target_b
    treated = positive & meta.guide_pass & id_pairs.isin(pairs.index)
    selected = meta.loc[controls | treated, ["barcode", "gemgroup"]].copy()
    selected["condition_role"] = np.where(controls[selected.index], "T_control", "test")
    selected["condition"] = id_pairs.loc[selected.index].fillna("")
    selected.index = row.loc[selected.index].to_numpy()
    sizes = selected.loc[selected.condition_role.eq("test")].groupby("condition").size()
    if not np.array_equal(sizes.reindex(pairs.index), pairs.n_cells) or len(sizes) != 27:
        raise ValueError("Unexpected test-pair barcode coverage.")
    return selected.sort_index()
