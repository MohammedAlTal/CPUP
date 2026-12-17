import numpy as np
import pandas as pd

from .ensemble_parent_features import ensemble_parent_features


def ensemble_half_features(rows: pd.DataFrame, halves: pd.DataFrame, scale: float) -> tuple[np.ndarray, np.ndarray]:
    """Build matching parent features for both disjoint cell halves in each of the ten splits."""
    seeds = list(range(4500, 4510))
    if set(halves["seed"]) != set(seeds) or halves.duplicated(["target", "seed"]).any():
        raise ValueError("Each target needs unique split-half measurements for seeds 4500–4509.")
    features = []
    for column in ("score_a", "score_b"):
        by_target = halves.pivot(index="target", columns="seed", values=column).reindex(columns=seeds)
        a = by_target.reindex(rows["target_a"]).to_numpy() / scale
        b = by_target.reindex(rows["target_b"]).to_numpy() / scale
        if not np.isfinite(a).all() or not np.isfinite(b).all():
            raise ValueError("Each development pair needs two finite parent responses in every half and split.")
        features.append(ensemble_parent_features(a, b))
    return features[0], features[1]
