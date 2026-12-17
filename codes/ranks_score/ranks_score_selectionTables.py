import numpy as np
import pandas as pd

from .selection_scores import selection_scores


def selection_tables(cases, programs, draws, center_losses, variance_losses):
    """Pair the two forecasts of each double before resampling, then compare the two selectors."""
    keys = ["target_a", "target_b"]
    cases = cases.reset_index(drop=True)
    pairs = cases.groupby(keys, sort=True).indices
    targets = cases.groupby("held_target", sort=True).indices
    shape = (len(draws), len(cases), len(programs))
    if (not pairs or len(set(programs)) != len(programs) or len(set(draws)) != len(draws)
            or cases[keys + ["held_target", "development_fold"]].isna().any().any()
            or cases.target_a.eq(cases.target_b).any()
            or cases.duplicated(keys + ["held_target"]).any()
            or not (cases.held_target.eq(cases.target_a) | cases.held_target.eq(cases.target_b)).all()
            or any(len(rows) != 2 for rows in pairs.values())
            or cases.groupby(keys).development_fold.nunique().max() != 1):
        raise ValueError("Each double requires one context per distinct parent and one development fold.")
    if len({frozenset(pair) for pair in pairs}) != len(pairs):
        raise ValueError("Duplicate pairs appear in opposite target orders.")
    by_pair, by_target, by_program = [], [], []
    for loss in [center_losses, variance_losses]:
        if loss.shape != shape or not np.isfinite(loss).all() or np.any(loss < 0):
            raise ValueError("Expected aligned finite, nonnegative absolute errors.")
        by_context = loss.mean(axis=2)
        by_pair.append(np.stack([by_context[:, rows].mean(axis=1) for rows in pairs.values()], axis=1))
        by_target.append(np.stack([by_context[:, rows].mean(axis=1) for rows in targets.values()], axis=1))
        by_program.append(loss.mean(axis=(0, 1)))
    pair_scores = selection_scores(*(values.mean(axis=0) for values in by_pair))
    pair_keys = pd.DataFrame(list(pairs), columns=keys)
    pair_keys["development_fold"] = [cases.development_fold.iloc[rows[0]] for rows in pairs.values()]
    pair_scores = pd.concat([pair_keys, pair_scores], axis=1)
    target_scores = selection_scores(*(values.mean(axis=0) for values in by_target))
    target_scores.insert(0, "n_pairs", [len(rows) for rows in targets.values()])
    target_scores.insert(0, "held_target", list(targets))
    deletions = []
    for target in targets:
        keep = pair_keys.target_a.ne(target) & pair_keys.target_b.ne(target)
        if not keep.any():
            raise ValueError("Target removal cannot leave an empty pair set.")
        scores = pair_scores.loc[keep, ["center_mae", "variance_mae"]].mean()
        row = selection_scores([scores.center_mae], [scores.variance_mae]).iloc[0].to_dict()
        deletions.append(dict(removed_target=target, n_removed_pairs=int((~keep).sum()),
                              n_scored_pairs=int(keep.sum()), **row))
    program_scores = selection_scores(*by_program)
    program_scores.insert(0, "program", programs)
    overall, draw_scores = [], []
    for weighting, values in [("pair", by_pair), ("target", by_target)]:
        per_draw = selection_scores(*(scores.mean(axis=1) for scores in values))
        per_draw.insert(0, "draw", draws)
        per_draw.insert(0, "weighting", weighting)
        draw_scores.append(per_draw)
        differences = per_draw.variance_minus_center
        mean = selection_scores([per_draw.center_mae.mean()], [per_draw.variance_mae.mean()]).iloc[0]
        overall.append(dict(weighting=weighting, n_pairs=len(pairs), n_targets=len(targets),
                            n_programs=len(programs), n_draws=len(draws), **mean.to_dict(),
                            draws_favor_center=int((differences > 0).sum()),
                            draws_favor_variance=int((differences < 0).sum()),
                            draws_tied=int((differences == 0).sum()),
                            draw_difference_q025=differences.quantile(.025),
                            draw_difference_q975=differences.quantile(.975),
                            mean_difference_mc_se=differences.std(ddof=1) / np.sqrt(len(draws))))
    rng = np.random.default_rng(4480)
    pair_differences = pair_scores.variance_minus_center.to_numpy()
    sampled = rng.choice(pair_differences, size=(4000, len(pairs)), replace=True).mean(axis=1)
    overall[0]["pair_bootstrap_low"], overall[0]["pair_bootstrap_high"] = np.quantile(sampled, [.025, .975])
    return {"overall": pd.DataFrame(overall), "pair-scores": pair_scores, "target-scores": target_scores,
            "target-deletions": pd.DataFrame(deletions), "program-scores": program_scores,
            "draw-scores": pd.concat(draw_scores, ignore_index=True)}
