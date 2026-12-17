import numpy as np
import pandas as pd

from ..cross_panel_review.endpoint_groups import endpoint_groups


def summarize_graph_losses(data, reference):
    """Compare equal-pair held-out losses, averaging the twenty rewiring losses within each pair first."""
    models = ["ridge", "ensemble"]
    loss = data.copy()
    loss[models] = loss[models].sub(loss.observed, axis=0).abs().div(loss.scale, axis=0)
    keys = ["pair_id", "development_fold", "panel_id", "graph"]
    per_program = loss.groupby(keys, as_index=False)[models].mean()
    per_pair = per_program.groupby(["pair_id", "development_fold", "graph"], as_index=False)[models].mean()
    groups = endpoint_groups().reset_index()
    by_group = per_program.merge(groups, on="panel_id", validate="many_to_one")
    by_group = by_group.groupby(["endpoint_group", "pair_id", "graph"], as_index=False)[models].mean()
    overall, details, leverage = [], [], []
    targets = reference.reset_index().set_index("pair_id")[["target_a", "target_b"]].drop_duplicates()
    nulls = sorted(data.loc[data.graph.str.startswith("rewire_"), "graph"].unique())
    for model in models:
        paired = per_pair.pivot(index="pair_id", columns="graph", values=model).sort_index()
        boot = np.random.default_rng(4480).multinomial(len(paired), np.full(len(paired), 1/len(paired)), size=4000)
        null_scores = paired[nulls].mean()
        for comparison, baselines in [("real_vs_none", ["none"]), ("real_vs_rewired", nulls)]:
            baseline = paired[baselines].mean(axis=1)
            gain = baseline - paired.real
            estimates = boot @ gain.to_numpy() / len(paired)
            lower, upper = np.quantile(estimates, [0.025, 0.975])
            overall.append(dict(model=model, comparison=comparison, n_pairs=len(paired),
                                real_mae=paired.real.mean(), control_mae=baseline.mean(), absolute_gain=gain.mean(),
                                percent_gain=100*gain.mean()/baseline.mean(), ci_low=lower, ci_high=upper,
                                pairs_improved=int(gain.gt(1e-12).sum()), pairs_tied=int(gain.abs().le(1e-12).sum()),
                                rewires_with_smaller_error=int(null_scores.lt(paired.real.mean()-1e-12).sum()),
                                rewires_tied=int(null_scores.sub(paired.real.mean()).abs().le(1e-12).sum())))
            for parent in sorted(set(targets.target_a) | set(targets.target_b)):
                removed = targets.index[targets.eq(parent).any(axis=1)]
                keep = gain.drop(index=removed)
                leverage.append(dict(model=model, comparison=comparison, omitted_parent=parent, n_pairs=len(keep),
                                     absolute_gain=keep.mean()))
            for group, values in by_group.groupby("endpoint_group"):
                gp = values.pivot(index="pair_id", columns="graph", values=model).loc[paired.index]
                group_gain = gp[baselines].mean(axis=1) - gp.real
                ci = np.quantile(boot @ group_gain.to_numpy()/len(gp), [.025, .975])
                details.append(dict(model=model, comparison=comparison, endpoint_group=group,
                                    absolute_gain=group_gain.mean(), ci_low=ci[0], ci_high=ci[1]))
    return {"comparisons": pd.DataFrame(overall), "program-groups": pd.DataFrame(details),
            "pair-errors": per_pair, "model-scores": per_pair.groupby("graph", as_index=False)[models].mean(),
            "parent-omission": pd.DataFrame(leverage)}
