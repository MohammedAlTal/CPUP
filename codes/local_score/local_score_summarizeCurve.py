import numpy as np
import pandas as pd

from ..local_adaptation.budgets import BUDGETS
from .first_sustained import first_sustained
from .omit_parent import omit_parent
from .pair_bootstrap import pair_bootstrap
from .recovery_bounds import recovery_bounds


MODELS = ["adapted", "local", "addition", "frozen_source", "archived_local_ensemble"]


def summarize_curve(rows):
    """Summarize one screen and assay by paired budget, keeping training draws and test pairs distinct."""
    ids = rows[["pair_id", "outer_fold"]].drop_duplicates().sort_values(["outer_fold", "pair_id"])
    if ids.pair_id.duplicated().any() or set(ids.outer_fold) != set(range(1, 6)):
        raise ValueError("Each pair must have exactly one of the five held-out folds.")
    n_pairs = len(ids)
    folds = ids.outer_fold.to_numpy()
    pairs = ids.pair_id.to_numpy()
    n_draws = 40
    draw_ids = np.arange(n_draws)
    if set(rows.budget) != set(BUDGETS) or set(rows.draw) != set(draw_ids):
        raise ValueError("Missing a registered budget or calibration draw.")
    if not np.isfinite(rows[MODELS]).all().all() or (rows[MODELS] < 0).any().any():
        raise ValueError("All pair-level absolute errors must be finite and nonnegative.")
    weights = pair_bootstrap(folds)
    headers, means, draw_errors = [], [], []
    grid = pd.MultiIndex.from_product([draw_ids, pairs], names=["draw", "pair_id"])
    pair_to_fold = pd.Series(folds, index=pairs)
    train_size = n_pairs - pair_to_fold.map(ids.outer_fold.value_counts()).to_numpy()
    for budget in BUDGETS:
        view = rows.loc[rows.budget.eq(budget)].set_index(["draw", "pair_id"], verify_integrity=True)
        if len(view) != len(grid) or not grid.isin(view.index).all():
            raise ValueError(f"Budget {budget} does not score every draw on the same held-out pairs.")
        view = view.reindex(grid)
        expected = train_size if budget == "full" else np.full(n_pairs, int(budget))
        if not np.array_equal(view.n_local.to_numpy(), np.tile(expected, n_draws)):
            raise ValueError(f"The actual local counts disagree with budget {budget}.")
        errors = view[MODELS].to_numpy().reshape(n_draws, n_pairs, len(MODELS))
        if budget in ("0", "full") and not np.allclose(errors, errors[0], atol=1e-10, rtol=0):
            raise ValueError("Endpoint budgets should be invariant to the training permutation.")
        # Only the models fit to the local calibration draw can change within a budget.
        if not np.allclose(errors[:, :, 2:], errors[0, :, 2:], atol=1e-10, rtol=0):
            raise ValueError("A frozen comparator varies across draws.")
        means.append(errors.mean(axis=0))
        draw_errors.append(errors.mean(axis=1))
        headers.append(dict(budget=budget, n_local_min=int(expected.min()), n_local_max=int(expected.max()),
                            n_pairs=n_pairs, n_draws=n_draws))

    losses = np.stack(means, axis=1)  # pair, budget, model
    draws = np.stack(draw_errors, axis=1)  # training permutation, budget, model
    np.testing.assert_allclose(losses[:, 0, 0], losses[:, 0, 3], atol=1e-10, rtol=0)
    np.testing.assert_allclose(losses[:, 0, 1], losses[:, 0, 2], atol=1e-10, rtol=0)
    np.testing.assert_allclose(losses[:, :, 2:] - losses[:, :1, 2:], 0, atol=1e-10, rtol=0)
    avg = losses.mean(axis=0)
    boot_means = (weights @ losses.reshape(n_pairs, -1)).reshape(len(weights), len(BUDGETS), len(MODELS))
    low, high = np.quantile(boot_means, [0.025, 0.975], axis=0)
    p10, p90 = np.quantile(draws, [0.1, 0.9], axis=0)
    curves, contrasts, recovery = [], [], []
    for k, header in enumerate(headers):
        for j, model in enumerate(MODELS):
            curves.append(dict(**header, model=model, mae=avg[k,j], ci_low=low[k,j], ci_high=high[k,j],
                               subset_p10=p10[k,j], subset_p90=p90[k,j]))
        for comparator in ("local", "addition", "frozen_source"):
            j = MODELS.index(comparator)
            delta = boot_means[:,k,j] - boot_means[:,k,0]
            lower, upper = np.quantile(delta, [0.025, 0.975])
            draw_diff = draws[:,k,j] - draws[:,k,0]
            subset_low, subset_high = np.quantile(draw_diff, [0.1, 0.9])
            contrasts.append(dict(**header, comparator=comparator, gain=avg[k,j]-avg[k,0],
                                  ci_low=lower, ci_high=upper, subset_p10=subset_low, subset_p90=subset_high))

    source = losses[:, 0, MODELS.index("frozen_source")]
    local_full = losses[:, -1, MODELS.index("local")]
    gap = (source - local_full).mean()
    adapted = losses[:, :, MODELS.index("adapted")]
    margins = (0.1 * source + 0.9 * local_full)[:, None] - adapted
    margin = margins.mean(axis=0)
    lower = recovery_bounds(margins, weights)
    central_first = first_sustained(margin, BUDGETS) if gap > 0 else "undefined"
    supported_first = first_sustained(lower, BUDGETS) if gap > 0 else "undefined"
    fraction = (source[:, None] - adapted).mean(axis=0) / gap if gap > 0 else np.full(len(BUDGETS), np.nan)
    target = 0.1 * source.mean() + 0.9 * local_full.mean()
    passed_draws = (draws[:, :, MODELS.index("adapted")] <= target).sum(axis=0)
    for k, header in enumerate(headers):
        recovery.append(dict(**header, source_mae=source.mean(), full_local_ridge_mae=local_full.mean(),
                             target_mae=target, recovery_fraction=fraction[k],
                             n_draws_at_target=int(passed_draws[k]) if gap > 0 else np.nan,
                             recovery_margin=margin[k], simultaneous_lower=lower[k],
                             first_sustained_budget=central_first, first_supported_budget=supported_first))
    return {"curves": pd.DataFrame(curves), "contrasts": pd.DataFrame(contrasts),
            "recovery": pd.DataFrame(recovery), "parent-omission": omit_parent(pairs, source, local_full, adapted, BUDGETS)}
