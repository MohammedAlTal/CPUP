import numpy as np


def sensitivity_gains(frame, group, weights):
    """Score candidate-specific parent controls and rank-limited models on identical pairs."""
    output = []
    for assay, sub in frame.loc[frame.assay.ne("none")].groupby("assay"):
        sub = sub.sort_values("pair_id")
        checks = [(m, "candidate_parents", "matched_"+m+"_singles", "matched_"+m+"_measured")
                  for m in ("ridge", "ensemble")]
        checks.extend([("ridge", "rank_one", "ridge", "ridge_rank1"),
                       ("ridge", "inner_selected_rank", "ridge", "ridge_rank_selected")])
        for model, check, base, meas in checks:
            gain = (sub[base] - sub[meas]).to_numpy()
            ci = np.quantile(weights @ gain / len(sub), [.025, .975])
            output.append(dict(model=model, check=check, assay=assay, endpoint_group=group,
                               n_pairs=len(sub), baseline_mae=sub[base].mean(), measured_mae=sub[meas].mean(),
                               absolute_gain=gain.mean(), percent_gain=100*gain.mean()/sub[base].mean(),
                               ci_low=ci[0], ci_high=ci[1]))
    return output
