"""Select the three control constructs and balance measurement roles."""

import numpy as np
import pandas as pd

from .norman_release import CONTROL_CONSTRUCTS


def assign_control_pools(
    cells: pd.DataFrame, library_totals: np.ndarray, seed: int = 4480,
) -> pd.Series:
    """Shuffle valid controls within each lane and construct and assign them S, D or T."""
    if len(cells) != len(library_totals):
        raise ValueError("Cell metadata and library totals must share the barcode axis.")
    eligible = cells.loc[
        cells["guide_pass"] & cells["construct"].isin(CONTROL_CONSTRUCTS) & (library_totals > 0)
    ]
    if eligible["gemgroup"].isna().any():
        raise ValueError("A retained control has no lane.")
    rng = np.random.default_rng(seed)
    pools = pd.Series("", index=cells.index, name="control_pool", dtype=object)
    roles = np.array(["S", "D", "T"])
    offset = 0
    for _, block in eligible.groupby(["gemgroup", "construct"], sort=True):
        ordered = block.sort_values("barcode").index.to_numpy()
        shuffled = rng.permutation(ordered)
        pools.loc[shuffled] = roles[(np.arange(len(shuffled)) + offset) % 3]
        offset = (offset + len(shuffled)) % 3
    return pools
