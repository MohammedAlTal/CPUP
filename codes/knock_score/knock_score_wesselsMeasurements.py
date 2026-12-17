import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from .panel_registry_shifts import panel_registry_shifts
from .variance_measure_draws import variance_measure_draws


def wessels_measurements(cells, pairs, panels, scenario="primary"):
    """Build aligned single, half-sample and double scores with one reference per measurement role."""
    if scenario not in {"primary", "published", "omit_L1", "reference_T"}:
        raise ValueError("Unknown reference check.")
    if scenario == "published":
        cells = cells.assign(library_umis=cells.published_rna_umis)
    if scenario == "omit_L1":
        cells = cells.loc[cells.gemgroup.ne("L1")]
    reference = "T" if scenario == "reference_T" else "D"
    arrays = {key: pairs[key].to_numpy(dtype=str) for key in ["target_a", "target_b"]}
    arrays.update(folds=pairs.development_fold.to_numpy(), panels=np.array(list(panels)))
    singles = cells.loc[cells.pool.isin(["S", "single"])].reset_index(drop=True)
    doubles = cells.loc[cells.pool.isin([reference, "double"])].reset_index(drop=True)
    if not set(singles.barcode).isdisjoint(doubles.barcode):
        raise ValueError("Control or cell overlap between single and double measurements.")
    for name, seed, table in [("single", 4517, singles), ("double", 4518, doubles)]:
        point, draws, _ = variance_measure_draws(table, panels, seed, 300)
        arrays[name + "s"], arrays[name + "_draws"] = point, draws
        arrays[name + "_n"] = np.bincount(table.loc[table.condition_id.ge(0), "condition_id"])
    markers = pd.Index(sum(panels.values(), []))
    targets, shifts = panel_registry_shifts(singles, csr_matrix(singles[markers].to_numpy()), markers)
    arrays["targets"] = targets.to_numpy(dtype=str)
    if not np.array_equal(arrays["targets"], singles.query("condition_id >= 0").groupby("condition_id").condition.first()):
        raise ValueError("Single order changed.")
    groups = np.split(shifts, np.cumsum(list(map(len, panels.values())))[:-1], axis=2)
    scores = np.stack([x.mean(axis=2) for x in groups], axis=2)
    if not np.allclose(scores[0], arrays["singles"], atol=1e-12, rtol=0):
        raise ValueError("Independent single score check failed.")
    arrays["halves"] = scores[1:].reshape(10, 2, len(targets), 4)
    return arrays
