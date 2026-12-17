import numpy as np
import pandas as pd


def stratified_pca_sample(cells: pd.DataFrame, strata: list[str], cap: int,
                          rng: np.random.Generator) -> pd.DataFrame:
    """Allocate a proportional sample across nonempty strata and draw barcodes without replacement."""
    groups = [block.sort_values("barcode") for _, block in cells.groupby(strata, sort=True)]
    size = np.array([len(block) for block in groups], dtype=int)
    n = min(cap, len(cells))
    if n < len(size) or n == 0:
        raise ValueError("The sampling cap must cover each nonempty stratum.")
    ideal = n * size / size.sum()
    quota = np.maximum(1, np.floor(ideal).astype(int))
    while quota.sum() < n:
        quota[np.argmax(np.where(quota < size, ideal - quota, -np.inf))] += 1
    while quota.sum() > n:
        quota[np.argmax(np.where(quota > 1, quota - ideal, -np.inf))] -= 1
    chosen = [block.iloc[rng.permutation(len(block))[:count]] for block, count in zip(groups, quota)]
    return pd.concat(chosen, ignore_index=True)
