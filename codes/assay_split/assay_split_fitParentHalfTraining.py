import numpy as np
import pandas as pd

from .development_ridge_path import PENALTIES
from .ensemble_display import PRIMARY_PROGRAMS
from .ensemble_half_features import ensemble_half_features
from .ensemble_parent_features import ensemble_parent_features
from .fit_ridge_fold import RIDGE_PENALTY, fit_ridge_fold
from .tune_development_ridge import tune_development_ridge


def fit_parent_half_training(rows, halves, *, include_parent_holdouts=True):
    """Refit both residual definitions and feature widths without any held-out double labels."""
    keys = ["target_a", "target_b", "development_fold"]
    groups = {p: rows.loc[rows.panel_id.eq(p)].sort_values(keys).reset_index(drop=True)
              for p in PRIMARY_PROGRAMS}
    cohort = groups[PRIMARY_PROGRAMS[0]][keys]
    if (len(cohort) != 104 or cohort.duplicated(keys[:2]).any()
            or cohort.groupby("development_fold").size().to_dict() != {1: 21, 2: 21, 3: 21, 4: 21, 5: 20}
            or any(not group[keys].equals(cohort) for group in groups.values())):
        raise ValueError("All four programs require the same 104 development pairs and five folds.")
    full = {p: ensemble_parent_features((g.single_a_score / g.scale).to_numpy(),
                                        (g.single_b_score / g.scale).to_numpy()) for p, g in groups.items()}
    cross = np.concatenate(list(full.values()), axis=1)
    folds = cohort.development_fold.to_numpy(dtype=int)
    splits = [(f"fold_{fold}", folds == fold) for fold in range(1, 6)]
    if include_parent_holdouts:
        for parent in sorted(set(cohort.target_a) | set(cohort.target_b)):
            incident = cohort.target_a.eq(parent) | cohort.target_b.eq(parent)
            splits.append((parent, incident.to_numpy()))

    predictions, fits = [], []
    fixed = PENALTIES.index(RIDGE_PENALTY)
    for panel, group in groups.items():
        scale = group.scale.iloc[0]
        single_halves = halves.loc[halves.panel_id.eq(panel)]
        a, b = ensemble_half_features(group, single_halves, scale)
        features = np.concatenate([a, b], axis=1)
        other_sum = np.concatenate([b[:, :, 0], a[:, :, 0]], axis=1)
        observed = group.observed_shift.to_numpy() / scale
        residuals = observed[:, None, None] - np.stack([features[:, :, 0], other_sum], axis=2)
        addition = group.additive_score.to_numpy() / scale
        full_residual = observed - addition
        designs = {
            "halves": (features, residuals, full[panel]),
            "three": (full[panel], full_residual[:, None], full[panel]),
            "twelve": (cross, full_residual[:, None], cross),
        }
        for split, held in splits:
            out = group.loc[held, [*keys, "panel_id", "scale", "observed_shift", "additive_score"]].copy()
            out = out.rename(columns={"additive_score": "addition"})
            out["holdout"] = split
            out["partner_absent"] = False
            if not split.startswith("fold_"):
                seen = set(cohort.target_a[~held]) | set(cohort.target_b[~held])
                out["partner_absent"] = ~out.target_a.isin(seen) & ~out.target_b.isin(seen)
            reference, _ = fit_ridge_fold(full[panel][~held], full_residual[~held], full[panel][held])
            out["ridge"] = scale * (addition[held] + reference)
            for design, (x, y, at_prediction) in designs.items():
                path, tuned, tuning = tune_development_ridge(x, y, at_prediction, full_residual, folds, held)
                fits.append({"holdout": split, "panel_id": panel, "design": design,
                             "training_pairs": int((~held).sum()), "held_pairs": int(held.sum()), **tuning})
                if design == "halves":
                    for column, arm in enumerate(("same", "opposite")):
                        out[arm] = scale * (addition[held] + path[fixed, :, column])
                        out[arm + "_tuned"] = scale * (addition[held] + tuned[:, column])
                else:
                    out[design] = scale * (addition[held] + tuned[:, 0])
            predictions.append(out)
    forecasts = pd.concat(predictions, ignore_index=True)
    by_fold = forecasts.holdout.str.startswith("fold_")
    primary = forecasts.loc[by_fold].drop(columns=["holdout", "partner_absent"])
    return {"predictions": primary.reset_index(drop=True),
            "parent-holdouts": forecasts.loc[~by_fold].reset_index(drop=True), "tuning": pd.DataFrame(fits)}
