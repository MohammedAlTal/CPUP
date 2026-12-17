import hashlib

import numpy as np
import pandas as pd

from .variance_measure_draws import variance_measure_draws


def variance_measure_arrays(singles, doubles, panels, pairs, frozen, reference, labels, draws):
    """Check control identities, support and native measurements before returning the two paired bootstrap arrays."""
    if not set(singles.barcode).isdisjoint(doubles.barcode):
        raise ValueError("Parent and double measurements share a cell.")
    treated = singles.condition_role.eq("single")
    targets = pd.Index(sorted(singles.loc[treated, "single_target"].unique()))
    singles = singles.assign(condition_id=targets.get_indexer(singles.single_target))
    if len(targets) != 105 or not singles.condition_id.ge(0).equals(treated):
        raise ValueError("Unexpected parent conditions or S controls.")
    keys = ["target_a", "target_b"]
    pair_index = pd.MultiIndex.from_frame(pairs[keys])
    if len(pairs) != 104 or not pair_index.is_unique or not pair_index.is_monotonic_increasing:
        raise ValueError("Use the original sorted Norman development pairs.")
    expected = {
        "S": reference.pivot(index="target", columns="panel_id", values="score").loc[targets, list(panels)],
        "D": labels.pivot(index=keys, columns="panel_id", values="observed_shift").loc[pair_index, list(panels)],
    }
    support = {
        "S": reference.groupby("target").n_cells.first().loc[targets].to_numpy(),
        "D": pairs.n_cells.to_numpy(),
    }
    arrays = {
        "panels": np.asarray(list(panels)), "targets": targets.to_numpy(dtype=str),
        "target_a": pairs.target_a.to_numpy(dtype=str), "target_b": pairs.target_b.to_numpy(dtype=str),
        "folds": pairs.development_fold.to_numpy(dtype=int),
    }
    checks = {}
    for pool, label, table, seed in (("S", "single", singles, 4517), ("D", "double", doubles, 4518)):
        controls = table.loc[table.condition_id.eq(-1), "barcode"]
        digest = hashlib.sha256("".join(b + "\n" for b in sorted(controls)).encode()).hexdigest()
        if {"n_cells": len(controls), "barcode_sha256": digest} != frozen["control_pools"][pool]:
            raise ValueError(f"{pool} control membership differs from the frozen release.")
        n_cells = np.bincount(table.loc[table.condition_id.ge(0), "condition_id"])
        if not np.array_equal(n_cells, support[pool]):
            raise ValueError(f"{label} cell counts differ from the frozen measurements.")
        point, samples, strata = variance_measure_draws(table, panels, seed, draws)
        delta = np.max(np.abs(point - expected[pool].to_numpy()))
        if not delta < 1e-12 or not np.isfinite(samples).all():
            raise ValueError(f"Failed to reproduce the original {label} scores or obtain finite draws.")
        arrays[label + "s"] = point
        arrays[label + "_draws"] = samples
        arrays[label + "_n"] = n_cells
        checks[pool] = {"seed": seed, "strata": strata, "cells": int(n_cells.sum()),
                        "conditions": len(n_cells), "controls": len(controls), "control_sha256": digest,
                        "maximum_original_score_difference": float(delta)}
    return arrays, checks
