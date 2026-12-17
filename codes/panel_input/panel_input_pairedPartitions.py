from hashlib import sha256
import json

import numpy as np
import pandas as pd

from ..response_half_mask import response_half_mask
from .audit_pair_views import audit_pair_views
from .guide_views import guide_views
from .marker_design import CENTERS
from .observe_view import observe_view
from .reduced_center import reduced_center


def paired_partitions(root, dataset, cells, counts, pairs, original, weights, scales):
    """Score ten disjoint cell allocations, quarter-depth centers and registered physical-order checks."""
    norman = dataset == "norman"
    base = root / "results" / ("program_repeatability" if norman else "knockdown_replication")
    raw = pd.read_csv(base / "half-residuals.csv.gz")
    archived = json.loads((base / ("half-manifest.json" if norman else "measurement-manifest.json")).read_text())
    strata = ["condition_role", "condition", "gemgroup"] if norman else ["condition_role", "condition", "construct", "gemgroup"]
    blocks = list(cells.groupby(strata, sort=True).indices.values())
    first_seed = 4480 if norman else 4500
    seeds = np.arange(first_seed, first_seed + 10)
    arrays, audits, errors = {"seeds": seeds}, [], []
    scores, sizes, small, small_sizes = [], [], [], []
    checked = len(raw)
    for seed in seeds:
        first = response_half_mask(len(cells), blocks, seed)
        masks = [first, ~first]
        audits.extend(audit_pair_views(cells, *masks, dataset, "half", int(seed)))
        reduced_masks = []
        for side, keep in zip(("A", "B"), masks):
            old = archived["halves"][str(seed)][side] if norman else archived["partitions"][f"{seed}-{side}"]
            key = "sorted_barcodes_sha256" if norman else "sorted_barcode_sha256"
            if sha256("".join(cells.loc[keep, "barcode"] + "\n").encode()).hexdigest() != old[key]:
                raise ValueError("Half-cell selection differs from the archived RNA calculation.")
            prior = raw.loc[raw.seed.eq(seed) & raw.half.eq(side)]
            value, number, error = observe_view(cells, counts, original.index, keep, pairs, original, weights, scales, prior)
            scores.append(value)
            sizes.append(number)
            errors.append(error)
            if seed == first_seed:
                value, n_cells, reduced = reduced_center(cells, counts, keep, pairs, weights[list(CENTERS)].to_numpy(),
                                                         seed + 10000, strata)
                small.append(value)
                small_sizes.append(n_cells)
                reduced_masks.append(reduced)
        if seed == first_seed:
            audits.extend(audit_pair_views(cells, *reduced_masks, dataset, "quarter_center", int(seed)))
            if not norman:
                extra, counts_audit, error, n_views = guide_views(base, cells, counts, original.index, pairs,
                                                                 masks, original, weights, scales, seed)
                arrays.update(extra)
                audits.extend(counts_audit)
                errors.append(error)
                checked += n_views
    arrays.update({"half_double": np.stack(scores).reshape(10, 2, len(pairs), -1),
                   "half_double_cells": np.stack(sizes).reshape(10, 2, len(pairs)),
                   "quarter_center": np.stack(small), "quarter_center_cells": np.stack(small_sizes)})
    np.testing.assert_array_equal(arrays["half_double_cells"].sum(axis=1), np.tile(pairs.n_cells, (10, 1)))
    if not np.all(arrays["quarter_center_cells"] < arrays["half_double_cells"][0]):
        raise ValueError("Every quarter center must use fewer cells than its original half.")
    return arrays, audits, max(errors), checked
