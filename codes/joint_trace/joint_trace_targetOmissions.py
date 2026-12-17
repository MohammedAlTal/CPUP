import numpy as np
import pandas as pd


def target_omissions(losses, pairs, programs):
    """Remove every held-out pair containing each target and rescore the same biological and matched fits."""
    first, second = pairs.target_a.to_numpy(), pairs.target_b.to_numpy()
    targets = np.union1d(first, second)
    full_means = losses.mean(axis=1)
    full_gain = full_means[1:].mean(axis=0) - full_means[0]
    by_target, by_program = [], []
    for target in targets:
        keep = (first != target) & (second != target)
        if not keep.any():
            raise ValueError(f"Omitting {target} removes the whole cohort.")
        draw_means = losses[:, keep, :].mean(axis=1)
        # Add the equally weighted mean of the programs as the last column.
        combined = np.column_stack([draw_means, draw_means.mean(axis=1)])
        matched = combined[1:]
        mean = matched.mean(axis=0)
        advantage = mean - combined[0]
        as_good = (matched <= combined[0]).sum(axis=0)
        rows = pd.DataFrame(dict(omitted_target=target, n_removed=int((~keep).sum()), n_remaining=int(keep.sum()),
                                 n_draws=len(matched), biological_mae=combined[0], matched_mean_mae=mean,
                                 advantage=advantage, advantage_pct=100 * advantage / mean,
                                 n_random_as_good=as_good, p_one_sided=(as_good + 1) / len(combined),
                                 change_from_full=advantage - np.r_[full_gain, full_gain.mean()]))
        by_target.append(rows.iloc[[-1]])
        by_program.append(rows.iloc[:-1].assign(program=programs))
    return (pd.concat(by_target, ignore_index=True),
            pd.concat(by_program, ignore_index=True))
