import numpy as np
import pandas as pd

from .matched_score import matched_score


def holdout_tables(losses, cases, programs, addition_losses, anchor_ridge_losses):
    """Average the two target-held predictions per pair and rescore both methods on identical subsets."""
    losses = np.asarray(losses, dtype=float)
    cases = cases.reset_index(drop=True)
    pair_cols = ["target_a", "target_b"]
    n_cases, n_programs = len(cases), len(programs)
    baselines = np.stack([addition_losses, anchor_ridge_losses])
    if (losses.ndim != 3 or losses.shape[1:] != (n_cases, n_programs)
            or baselines.shape != (2, n_cases, n_programs) or not np.isfinite(losses).all()
            or (losses < 0).any() or not np.isfinite(baselines).all() or (baselines < 0).any()):
        raise ValueError("Loss and baseline arrays must be finite, nonnegative, and aligned to cases and programs.")
    if (cases[pair_cols + ["held_target"]].isna().any().any() or cases.target_a.eq(cases.target_b).any()
            or cases.duplicated(pair_cols + ["held_target"]).any()
            or not (cases.held_target.eq(cases.target_a) | cases.held_target.eq(cases.target_b)).all()):
        raise ValueError("Each held target must be a unique endpoint of its pair.")
    pair_groups = cases.groupby(pair_cols, sort=True).indices
    target_groups = cases.groupby("held_target", sort=True).indices
    if any(len(indices) != 2 for indices in pair_groups.values()):
        raise ValueError("Every pair must be tested twice, once with each endpoint held out.")
    # Append the fixed additive and anchor-only baselines for identical weighting throughout.
    all_errors = np.concatenate((losses, baselines), axis=0)
    context_means = all_errors.mean(axis=2)
    pair_means = np.column_stack([context_means[:, rows].mean(axis=1) for rows in pair_groups.values()])
    target_means = np.column_stack([context_means[:, rows].mean(axis=1) for rows in target_groups.values()])
    summary, target_scores, deletions, program_scores = [], [], [], []
    draw_scores = {}
    for weighting, averaged in [("pair", pair_means), ("target", target_means)]:
        values = averaged.mean(axis=1)
        draw_scores[weighting + "_balanced_mae"] = values[:-2]
        summary.append(dict(weighting=weighting, **matched_score(values[:-2]), addition_mae=values[-2],
                            anchor_ridge_mae=values[-1], n_pairs=len(pair_groups), n_targets=len(target_groups),
                            n_programs=n_programs, n_predictions=n_cases))
    pair_names = np.array(list(pair_groups))
    for i, (target, rows) in enumerate(target_groups.items()):
        scored = target_means[:, i]
        target_scores.append(dict(held_target=target, n_pairs=len(rows), **matched_score(scored[:-2]),
                                  addition_mae=scored[-2], anchor_ridge_mae=scored[-1]))
        keep = (pair_names != target).all(axis=1)
        if not np.any(keep):
            raise ValueError("A target deletion empties the set of scored pairs.")
        kept = pair_means[:, keep].mean(axis=1)
        deletions.append(dict(removed_target=target, n_removed_pairs=int((~keep).sum()), n_scored_pairs=int(keep.sum()),
                              **matched_score(kept[:-2]), addition_mae=kept[-2], anchor_ridge_mae=kept[-1]))
    # Every pair supplies exactly two equally weighted contexts for each program.
    by_program = all_errors.mean(axis=1)
    for i, program in enumerate(programs):
        scored = by_program[:, i]
        program_scores.append(dict(program=program, **matched_score(scored[:-2]), addition_mae=scored[-2],
                                   anchor_ridge_mae=scored[-1]))
    return {
        "overall": pd.DataFrame(summary), "target-scores": pd.DataFrame(target_scores),
        "target-deletions": pd.DataFrame(deletions), "program-scores": pd.DataFrame(program_scores),
        "draw-scores": pd.DataFrame(draw_scores).rename_axis("draw").reset_index(),
    }
