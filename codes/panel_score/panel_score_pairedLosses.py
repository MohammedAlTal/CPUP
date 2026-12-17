import pandas as pd

from .endpoint_groups import endpoint_groups
from .loss_summary import loss_summary


def paired_losses(data, dataset, primary_seed):
    """Collapse reciprocal cell views before comparing models across gene pairs and hidden RNA programs."""
    models = ["addition", "calibrated_sum", "ridge_singles", "ridge_measured", "ridge_shuffled",
              "ensemble_singles", "ensemble_measured", "ensemble_shuffled"]
    keys = ["scenario", "seed", "pair_id", "target_a", "target_b", "development_fold", "input_half", "panel_id"]
    raw = data[keys].join(data[models].sub(data.observed, axis=0).abs().div(data.scale, axis=0))
    raw["endpoint_group"] = raw.panel_id.map(endpoint_groups().endpoint_group)
    if raw.endpoint_group.isna().any():
        raise ValueError("Found a hidden endpoint outside the frozen group register.")
    pair_keys = ["pair_id", "target_a", "target_b", "development_fold"]
    combined, primary, per_pair = [], [], []
    for (scenario, seed), sub in raw.groupby(["scenario", "seed"], sort=True):
        pairs = sub.groupby(pair_keys)[models].mean()
        per_pair.append(pairs.reset_index().assign(dataset=dataset, scenario=scenario, seed=seed))
        combined.extend(dict(dataset=dataset, scenario=scenario, seed=seed, n_programs=sub.panel_id.nunique(), **row)
                        for row in loss_summary(pairs))
        if scenario == "mixed" and seed == primary_seed:
            for kind, column in [("group", "endpoint_group"), ("endpoint", "panel_id"),
                                 ("input_half", "input_half"), ("development_fold", "development_fold")]:
                for name, view in sub.groupby(column):
                    rows = view.groupby(pair_keys)[models].mean()
                    primary.extend(dict(dataset=dataset, level=kind, name=name, n_programs=view.panel_id.nunique(), **r)
                                   for r in loss_summary(rows))
    pair_metrics = pd.concat(per_pair, ignore_index=True)
    sets = [("all_mixed_seeds", pair_metrics.loc[pair_metrics.scenario.eq("mixed")])]
    if dataset == "wessels":
        sets.append(("both_guide_assignments", pair_metrics.loc[pair_metrics.scenario.isin(["guide_primary", "guide_swapped"])]))
    total_programs = raw.panel_id.nunique()
    for description, selection in sets:
        if selection.empty:
            raise ValueError(f"Missing {description} assessment in {dataset}.")
        counts = selection.groupby("pair_id").size()
        required = 10 if description == "all_mixed_seeds" else 2
        if not counts.eq(required).all():
            raise ValueError(f"{description} must contain all expected pair views.")
        pairs = selection.groupby(pair_keys)[models].mean()
        combined.extend(dict(dataset=dataset, scenario=description, seed=None, n_programs=total_programs, **r)
                        for r in loss_summary(pairs))
    return pd.DataFrame(combined), pd.DataFrame(primary), pair_metrics
