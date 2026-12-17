from math import ceil

import numpy as np
import pandas as pd


def assign_pair_partitions(pairs: pd.DataFrame) -> pd.DataFrame:
    """Shuffle sorted eligible pair keys into held-out test pairs and five development folds."""
    result = pairs.sort_values(["target_a", "target_b"]).reset_index(drop=True).copy()
    if result.duplicated(["target_a", "target_b"]).any():
        raise ValueError("Pair keys must be unique across the eligibility table.")
    result["split"] = "excluded"
    result["development_fold"] = pd.Series(pd.NA, index=result.index, dtype="Int64")
    eligible = result.index[result["eligible"]].to_numpy()
    n_test = ceil(len(eligible) / 5)
    if len(eligible) - n_test < 5:
        raise ValueError("The eligible cohort needs at least five development pairs after the test holdout.")
    shuffled = np.random.default_rng(4480).permutation(eligible)
    result.loc[shuffled[:n_test], "split"] = "test"
    development = np.sort(shuffled[n_test:])
    result.loc[development, "split"] = "development"
    shuffled_development = np.random.default_rng(4481).permutation(development)
    for fold, indexes in enumerate(np.array_split(shuffled_development, 5), start=1):
        result.loc[indexes, "development_fold"] = fold
    return result
