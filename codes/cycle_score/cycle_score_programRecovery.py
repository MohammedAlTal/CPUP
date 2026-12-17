import numpy as np
import pandas as pd

from ..local_adaptation.budgets import BUDGETS
from ..local_adaptation_review.first_sustained import first_sustained
from ..local_adaptation_review.pair_bootstrap import pair_bootstrap
from ..local_adaptation_review.recovery_bounds import recovery_bounds


def program_recovery(folds, programs, pair_errors, draw_errors):
    """Estimate paired model differences and seven-program simultaneous recovery bounds."""
    n_pairs, n_programs, n_budgets, _ = pair_errors.shape
    weights = pair_bootstrap(folds)
    adapted, local, addition, frozen = np.moveaxis(pair_errors, -1, 0)
    source = frozen[:, :, 0]
    local_full = local[:, :, -1]
    gaps = source - local_full
    gap_ci = np.quantile(weights @ gaps, [0.025, 0.975], axis=0)
    targets = 0.1 * source + 0.9 * local_full
    margins = targets[:, :, None] - adapted
    lower = recovery_bounds(margins.reshape(n_pairs, -1), weights).reshape(n_programs, n_budgets)
    avg_margin = margins.mean(axis=0)
    averages = pair_errors.mean(axis=0)
    full_counts = n_pairs - np.bincount(folds)[1:]
    curve_stats = np.stack([adapted - local, adapted - addition], axis=-1)
    replications = (weights @ curve_stats.reshape(n_pairs, -1)).reshape(len(weights), n_programs, n_budgets, 2)
    diff_ci = np.quantile(replications, [0.025, 0.975], axis=0)
    by_program, by_budget = [], []
    for p, panel in enumerate(programs):
        gap = gaps[:, p].mean()
        positive = gap > 0
        target = targets[:, p].mean()
        mean_crossing = first_sustained(avg_margin[p], BUDGETS) if positive else "undefined"
        joint_crossing = first_sustained(lower[p], BUDGETS) if positive else "undefined"
        program_info = dict(panel_id=panel, n_pairs=n_pairs, n_draws=len(draw_errors),
                            full_n_local_min=full_counts.min(), full_n_local_max=full_counts.max(),
                            source_mae=source[:, p].mean(), full_local_ridge_mae=local_full[:, p].mean(),
                            source_local_gap=gap, source_local_gap_ci_low=gap_ci[0, p],
                            source_local_gap_ci_high=gap_ci[1, p],
                            target_mae=target if positive else np.nan,
                            first_sustained_budget=mean_crossing, first_supported_budget=joint_crossing)
        for k, budget in enumerate(BUDGETS):
            a, l, add, s = averages[p, k]
            subset = draw_errors[:, p, k, 0]
            low, high = np.quantile(subset, [0.1, 0.9])
            row = dict(**program_info, budget=budget,
                       n_local_min=full_counts.min() if budget == "full" else int(budget),
                       n_local_max=full_counts.max() if budget == "full" else int(budget),
                       adapted_mae=a, local_mae=l, addition_mae=add, frozen_source_mae=s,
                       adapted_minus_local=a-l, adapted_minus_local_ci_low=diff_ci[0, p, k, 0],
                       adapted_minus_local_ci_high=diff_ci[1, p, k, 0], adapted_minus_addition=a-add,
                       adapted_minus_addition_ci_low=diff_ci[0, p, k, 1],
                       adapted_minus_addition_ci_high=diff_ci[1, p, k, 1],
                       arithmetic_margin=avg_margin[p, k], simultaneous_lower=lower[p, k],
                       recovery_fraction=(s-a)/gap if positive else np.nan,
                       n_draws_at_target=int((subset <= target).sum()) if positive else np.nan,
                       adapted_subset_p10=low, adapted_subset_p90=high)
            by_budget.append(row)
        # The final row holds the full-budget paired comparisons and both sustained crossing estimates.
        by_program.append(by_budget[-1])
    return pd.DataFrame(by_program), pd.DataFrame(by_budget)
