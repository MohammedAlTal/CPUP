import pandas as pd


METRICS = ["calibrated_mae", "addition_mae", "signed_miss", "calibration_gain"]


def pair_strata(detail):
    """Average endpoints within a pair for every marginal, joint and overall direction group."""
    if detail.duplicated(["pair_id", "program_id"]).any():
        raise ValueError("Each Norman pair and program must occur once.")
    labels = ["parent_direction", "double_direction"]
    fixed = ["role", "pair_id", "target_a", "target_b", "development_fold"]
    frames = []
    for dimensions in [[], labels[:1], labels[1:], labels]:
        group = detail.groupby(fixed + dimensions)
        means = group[METRICS].mean()
        means["n_pair_programs"] = group.size()
        for name in set(labels) - set(dimensions):
            means[name] = "all"
        frames.append(means.reset_index())
    return pd.concat(frames, ignore_index=True).sort_values(["role", *labels, "pair_id"], ignore_index=True)
