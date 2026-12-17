import numpy as np
import pandas as pd


def compare_leaders(pair_rows):
    """Compare paired ensemble errors for the two leading families and omit all pairs containing each parent."""
    common = pair_rows.loc[pair_rows.task.eq("common") & pair_rows.family.ne("anchor_only")]
    records = []
    for (dataset, evaluation), sample in common.groupby(["dataset", "evaluation"]):
        errors = sample.pivot(index=["target_a", "target_b"], columns="family", values="ensemble").sort_index()
        ordered = errors.mean(axis=0).sort_values(kind="stable")
        best, next_best = ordered.index[:2]
        delta = (errors[next_best] - errors[best]).to_numpy()
        rng = np.random.default_rng(4480)
        boot = delta[rng.integers(len(delta), size=(4000, len(delta)))].mean(axis=1)
        parents = sorted(set(errors.index.get_level_values(0)) | set(errors.index.get_level_values(1)))
        wins, leaders, margins = 0, [], []
        for target in parents:
            keep = (errors.index.get_level_values(0) != target) & (errors.index.get_level_values(1) != target)
            means = errors.loc[keep].mean(axis=0)
            names = means.index[np.isclose(means, means.min(), atol=1e-12, rtol=0)].tolist()
            wins += int(best in names)
            leaders.extend(names)
            margins.append(means[next_best] - means[best])
        lo, hi = np.percentile(boot, [2.5, 97.5])
        records.append(dict(dataset=dataset, evaluation=evaluation, best=best, runner_up=next_best,
                            best_minus_runner_up_gain=delta.mean(), gain_ci_low=lo, gain_ci_high=hi,
                            n_parent_omissions=len(parents), best_first_or_tied_after_omitting_parent=wins,
                            first_after_omitting_parent="|".join(sorted(set(leaders))),
                            min_parent_omission_gain=min(margins), max_parent_omission_gain=max(margins)))
    return pd.DataFrame(records)
