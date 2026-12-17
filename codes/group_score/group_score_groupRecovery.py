import numpy as np
import pandas as pd

from ..local_adaptation.budgets import BUDGETS
from ..local_adaptation_review.first_sustained import first_sustained
from ..local_adaptation_review.pair_bootstrap import pair_bootstrap
from ..local_adaptation_review.recovery_bounds import recovery_bounds
from ..rotation_visuals.panel_labels import GROUPS


def group_recovery(folds, pair_errors, draw_errors):
    """Estimate sustained recovery and joint uncertainty across all group and budget comparisons."""
    n_pairs, n_groups, n_budgets, _ = pair_errors.shape
    weights = pair_bootstrap(folds)
    source = pair_errors[:, :, 0, 3]
    full_local = pair_errors[:, :, -1, 1]
    gaps = source - full_local
    gaps_ci = np.quantile(weights @ gaps, [0.025, 0.975], axis=0)
    target = 0.1 * source + 0.9 * full_local
    margins = target[:, :, None] - pair_errors[..., 0]
    joint_lower = recovery_bounds(margins.reshape(n_pairs, -1), weights).reshape(n_groups, n_budgets)
    mean_margin = margins.mean(axis=0)
    avg = pair_errors.mean(axis=0)
    full_counts = n_pairs - np.bincount(folds)[1:]
    by_group, by_budget = [], []
    for g, (group, (_, _, count)) in enumerate(GROUPS.items()):
        gap = gaps[:, g].mean()
        target_mae = target[:, g].mean()
        defined = gap > 0
        single_lower = recovery_bounds(margins[:, g], weights)
        group_values = dict(endpoint_group=group, n_programs=count, n_pairs=n_pairs, n_draws=len(draw_errors),
                            full_n_local_min=full_counts.min(), full_n_local_max=full_counts.max(),
                            source_mae=source[:, g].mean(), full_local_ridge_mae=full_local[:, g].mean(),
                            source_local_gap=gap, source_local_gap_ci_low=gaps_ci[0, g],
                            source_local_gap_ci_high=gaps_ci[1, g], target_mae=target_mae if defined else np.nan)
        point = first_sustained(mean_margin[g], BUDGETS) if defined else "undefined"
        supported = first_sustained(joint_lower[g], BUDGETS) if defined else "undefined"
        single = first_sustained(single_lower, BUDGETS) if defined else "undefined"
        by_group.append(dict(**group_values, first_sustained_budget=point, first_supported_budget=supported,
                             first_within_group_supported_budget=single))
        for k, budget in enumerate(BUDGETS):
            adapted, local, addition, frozen = avg[g, k]
            per_draw = draw_errors[:, g, k, 0]
            low, high = np.quantile(per_draw, [0.1, 0.9])
            by_budget.append(dict(
                **group_values, budget=budget,
                n_local_min=full_counts.min() if budget == "full" else int(budget),
                n_local_max=full_counts.max() if budget == "full" else int(budget),
                adapted_mae=adapted, local_mae=local, addition_mae=addition, frozen_source_mae=frozen,
                adapted_subset_p10=low, adapted_subset_p90=high,
                recovery_fraction=(frozen-adapted)/gap if defined else np.nan,
                recovery_margin=mean_margin[g, k] if defined else np.nan,
                simultaneous_lower=joint_lower[g, k] if defined else np.nan,
                within_group_lower=single_lower[k] if defined else np.nan,
                n_draws_at_target=int((per_draw <= target_mae).sum()) if defined else np.nan))
    return pd.DataFrame(by_group), pd.DataFrame(by_budget)
