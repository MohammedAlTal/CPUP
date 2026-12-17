from hashlib import sha256

import numpy as np
import pandas as pd


def variance_measure_draws(cells: pd.DataFrame, panels: dict, seed: int, draws: int) -> tuple:
    """Resample whole cells within condition, lane and guide, then reuse each reference draw across conditions."""
    markers = [marker for members in panels.values() for marker in members]
    data = cells[["library_umis", *markers]].to_numpy(dtype=np.int64)
    if cells.barcode.duplicated().any() or not cells.barcode.is_monotonic_increasing:
        raise ValueError("Bootstrap cells must have unique, sorted barcodes.")
    if np.any(data < 0) or np.any(data[:, 0] <= 0) or np.any(data[:, 1:].sum(axis=1) > data[:, 0]):
        raise ValueError("Invalid marker counts or library size.")
    keys = ["condition_id", "gemgroup", "guide_identity"]
    if cells[keys].isna().any().any():
        raise ValueError("Every bootstrap stratum needs condition, lane and guide identifiers.")
    n_conditions = int(cells.condition_id.max()) + 1
    lanes = {value: i for i, value in enumerate(sorted(cells.gemgroup.unique()))}
    control = np.zeros((draws + 1, len(lanes), data.shape[1]), dtype=np.int64)
    libraries = np.zeros((draws + 1, n_conditions, len(lanes)), dtype=np.int64)
    totals = np.zeros((draws + 1, n_conditions, len(markers)), dtype=np.int64)
    blocks = cells.groupby(keys, sort=True).indices
    for (condition, lane, guide), positions in blocks.items():
        # A separate stream per stratum keeps other pairs' bootstrap draws invariant to held-out cell counts.
        stream = sha256(f"{seed}\0{condition}\0{lane}\0{guide}".encode()).digest()
        rng = np.random.default_rng(int.from_bytes(stream[:16], "little"))
        values = data[positions]
        selected = rng.integers(len(values), size=(draws, len(values)))
        sums = np.vstack([values.sum(axis=0), values[selected].sum(axis=1)])
        if condition == -1:
            control[:, lanes[lane]] += sums
        else:
            libraries[:, condition, lanes[lane]] += sums[:, 0]
            totals[:, condition] += sums[:, 1:]
    size = libraries.sum(axis=2, keepdims=True)
    if np.any(size <= 0) or np.any(control[:, :, 0] <= 0):
        raise ValueError("Every condition and control lane must have positive library totals.")
    treated_cpm = totals / size * 1e6
    control_cpm = control[:, :, 1:] / control[:, :, :1] * 1e6
    matched = (libraries / size) @ control_cpm
    log_shift = np.log2(treated_cpm + 0.05) - np.log2(matched + 0.05)
    boundaries = np.cumsum([len(members) for members in panels.values()])[:-1]
    scores = np.stack([block.mean(axis=2) for block in np.split(log_shift, boundaries, axis=2)], axis=2)
    return scores[0], scores[1:], len(blocks)
