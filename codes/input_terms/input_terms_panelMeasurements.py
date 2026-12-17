import hashlib

import h5py
import numpy as np
import pandas as pd

from .allowed_cells import allowed_cells
from .response_shifts import response_shifts
from .selected_lane_counts import selected_lane_counts


def panel_measurements(root, h5ad, endpoints, markers):
    """Read the frozen cell populations, score fixed endpoints and align each observed double with its parents."""
    cells, pairs = allowed_cells(root)
    keep = endpoints.loc[endpoints.role.isin(["primary", "sensitivity"])].copy()
    selected = markers.loc[markers.program_id.isin(keep.program_id)]
    genes = sorted(selected.stable_gene_id.unique())
    weights = selected.pivot(index="stable_gene_id", columns="program_id", values="weight").fillna(0)
    weights = weights.loc[genes, keep.program_id]
    if (len(keep) != keep.program_id.nunique() or (weights < 0).any().any()
            or not np.allclose(weights.sum(), 1) or not np.array_equal(weights.gt(0).sum(), keep.marker_count)):
        raise ValueError("Frozen marker weights, count or panel identity failed validation.")
    with h5py.File(h5ad, "r") as handle:
        pooled = selected_lane_counts(handle, cells, selected)
    singles = response_shifts(pooled, genes, "single", "S_control").dot(weights)
    doubles = response_shifts(pooled, genes, "development", "D_control").dot(weights)
    if not np.isfinite(singles).all().all() or not np.isfinite(doubles).all().all() or len(singles) != 105:
        raise ValueError("Unexpected single- or double-target response measure.")
    key = ["pair_id", "target_a", "target_b", "development_fold", "n_cells"]
    scales = np.sqrt(singles.pow(2).mean()).clip(lower=0.05)
    output = []
    for endpoint in keep.itertuples():
        name = endpoint.program_id
        frame = pairs[key].copy()
        frame["program_id"] = name
        frame["endpoint_label"] = endpoint.endpoint_label
        frame["role"] = endpoint.role
        frame["scale"] = scales[name]
        parents = singles[name] / scales[name]
        frame["parent_a"] = parents.loc[pairs.target_a].to_numpy()
        frame["parent_b"] = parents.loc[pairs.target_b].to_numpy()
        frame["observed"] = doubles.loc[pairs.pair_id, name].to_numpy() / scales[name]
        output.append(frame)
    selection = {}
    for role, group in cells.groupby("condition_role", sort=True):
        barcodes = "".join(b + "\n" for b in sorted(group.barcode))
        selection[role] = {"n_cells": len(group), "barcode_sha256": hashlib.sha256(barcodes.encode()).hexdigest()}
    evidence = {"selected_cells": selection, "stable_id_marker_count": len(genes),
                "condition_lane_counts_sha256": hashlib.sha256(pooled.to_csv(index=False).encode()).hexdigest()}
    return pd.concat(output, ignore_index=True), singles, evidence
