import numpy as np
import pandas as pd

from .ensemble_display import MODEL_LABELS


def ensemble_paired_comparisons(pair_errors: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare each ensemble to its baselines using matched pairs, resampling and parent removal."""
    matrix = pair_errors.pivot(index=["target_a", "target_b"], columns="model", values="standardized_mae")
    matrix = matrix.sort_index()
    n = len(matrix)
    draws = np.random.default_rng(4482).integers(n, size=(2000, n))
    a, b = matrix.index.get_level_values("target_a"), matrix.index.get_level_values("target_b")
    parents = sorted(set(a) | set(b))
    comparisons, removals = [], []
    for model in ("program_blend", "repeatability_blend"):
        for comparator in MODEL_LABELS:
            if comparator == model or (model == "program_blend" and comparator == "repeatability_blend"):
                continue
            gain = (matrix[comparator] - matrix[model]).to_numpy()
            low, high = np.quantile(gain[draws].mean(axis=1), [.025, .975])
            pattern = {"model": model, "comparator": comparator}
            parent_rows = []
            for parent in parents:
                keep = (a != parent) & (b != parent)
                parent_rows.append({
                    **pattern, "omitted_parent": parent, "n_pairs_removed": int((~keep).sum()),
                    "n_pairs_remaining": int(keep.sum()),
                    "mean_standardized_advantage": gain[keep].mean() if keep.any() else np.nan,
                })
            removals.extend(parent_rows)
            remaining = pd.DataFrame(parent_rows)
            better, worse = int((gain > 1e-12).sum()), int((gain < -1e-12).sum())
            comparisons.append({
                **pattern, "n_pairs": n, "mean_standardized_advantage": gain.mean(),
                "n_better": better, "n_tied": n - better - worse, "n_worse": worse,
                "fraction_better": better / n, "bootstrap_replicates": len(draws),
                "bootstrap_seed": 4482, "bootstrap_p025": low, "bootstrap_p975": high,
                "parent_removal_min_advantage": remaining["mean_standardized_advantage"].min(),
                "parent_removal_max_advantage": remaining["mean_standardized_advantage"].max(),
                "parent_removal_min_pairs": int(remaining["n_pairs_remaining"].min()),
                "parent_removal_max_pairs": int(remaining["n_pairs_remaining"].max()),
            })
    return pd.DataFrame(comparisons), pd.DataFrame(removals)
