import numpy as np
import pandas as pd

from .pair_strata import METRICS


def direction_summaries(pair_groups, seed=4480, draws=10000):
    """Resample whole pairs jointly across strata and estimate differences in calibrated MAE."""
    pairs = pair_groups[["pair_id", "target_a", "target_b"]].drop_duplicates().set_index("pair_id").sort_index()
    n = len(pairs)
    sample = np.random.default_rng(seed).integers(0, n, size=(draws, n))
    frequencies = np.bincount((sample + np.arange(draws)[:, None] * n).ravel(), minlength=draws * n)
    weights = frequencies.reshape(draws, n).astype(float)
    parent_ids = sorted(set(pairs.target_a) | set(pairs.target_b))
    keep_target = ((pairs.target_a.to_numpy() != np.array(parent_ids)[:, None]) &
                   (pairs.target_b.to_numpy() != np.array(parent_ids)[:, None]))
    rows, contrasts, omissions = [], [], []
    for role, role_frame in pair_groups.groupby("role"):
        estimates = {}
        for key, group in role_frame.groupby(["parent_direction", "double_direction"]):
            aligned = group.set_index("pair_id")[METRICS].reindex(pairs.index)
            valid = aligned.calibrated_mae.notna().to_numpy()
            values = aligned.fillna(0).to_numpy()
            sampled_n = weights @ valid
            sampled = np.divide(weights @ values, sampled_n[:, None],
                                out=np.full((draws, len(METRICS)), np.nan), where=sampled_n[:, None] > 0)
            means = aligned.mean().to_numpy()
            limits = np.nanquantile(sampled, [.025, .975], axis=0)
            entry = {"role": role, "parent_direction": key[0], "double_direction": key[1],
                     "n_pairs": int(valid.sum()), "n_pair_programs": int(group.n_pair_programs.sum())}
            for i, metric in enumerate(METRICS):
                entry.update({metric: means[i], metric + "_low": limits[0, i], metric + "_high": limits[1, i]})
            rows.append(entry)
            remaining = keep_target @ valid.astype(int)
            omitted = np.divide(keep_target @ values[:, 0], remaining, out=np.full(len(parent_ids), np.nan),
                                where=remaining > 0)
            estimates[key] = (means[0], sampled[:, 0], omitted, valid)
        comparisons = [(("same", d), ("opposite", d)) for d in ["all", "above", "below"]]
        comparisons.extend([((p, "above"), (p, "below")) for p in ["all", "same", "opposite"]])
        for left, right in comparisons:
            if left not in estimates or right not in estimates:
                continue
            left_mae, left_draws, left_omit, left_valid = estimates[left]
            right_mae, right_draws, right_omit, right_valid = estimates[right]
            interval = np.nanquantile(left_draws - right_draws, [.025, .975])
            descriptor = {"role": role, "left_parent_direction": left[0], "left_double_direction": left[1],
                          "right_parent_direction": right[0], "right_double_direction": right[1]}
            contrasts.append({**descriptor, "left_n_pairs": int(left_valid.sum()),
                              "right_n_pairs": int(right_valid.sum()),
                              "pairs_in_both": int((left_valid & right_valid).sum()),
                              "calibrated_mae_difference": left_mae - right_mae,
                              "difference_low": interval[0], "difference_high": interval[1],
                              "bootstrap_draws_with_both": int(np.isfinite(left_draws - right_draws).sum())})
            for parent, delta in zip(parent_ids, left_omit - right_omit):
                omissions.append({**descriptor, "omitted_parent": parent, "calibrated_mae_difference": delta})
    return pd.DataFrame(rows), pd.DataFrame(contrasts), pd.DataFrame(omissions)
