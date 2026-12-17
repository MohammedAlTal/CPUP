import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .ensemble_half_features import ensemble_half_features
from .fit_ridge_fold import fit_ridge_fold
from .target_rank_correlation import target_rank_correlation


def audit_parent_half_residuals(labels: pd.DataFrame, scales: pd.DataFrame, halves: pd.DataFrame) -> dict:
    """Fit held-out half-based corrections and compare each against both parent-sum residuals."""
    keys = ["target_a", "target_b", "development_fold"]
    cohort = labels[keys].drop_duplicates()
    if (len(cohort) != 104 or cohort.duplicated(keys[:2]).any()
            or not cohort.target_a.lt(cohort.target_b).all()
            or cohort.groupby("development_fold").size().to_dict() != {1: 21, 2: 21, 3: 21, 4: 21, 5: 20}):
        raise ValueError("Expected 104 canonical development pairs, each in its original fold.")
    expected = pd.MultiIndex.from_frame(cohort.merge(pd.DataFrame({"panel_id": PRIMARY_PROGRAMS}), how="cross"))
    actual = pd.MultiIndex.from_frame(labels[[*keys, "panel_id"]])
    if (not actual.is_unique or len(actual) != len(expected) or not expected.difference(actual).empty
            or not np.isfinite(labels.observed_shift).all()):
        raise ValueError("Each development pair needs one finite double shift per primary program.")
    scale_map = scales.set_index("panel_id", verify_integrity=True).scale.loc[list(PRIMARY_PROGRAMS)]
    if not np.isfinite(scale_map).all() or not scale_map.gt(0).all():
        raise ValueError("All four fixed single-response scales must be finite and positive.")
    predictions, rotations = [], []
    for panel, group in labels.groupby("panel_id", sort=True):
        group = group.sort_values(keys)
        scale = scale_map[panel]
        half_a, half_b = ensemble_half_features(group, halves.loc[halves.panel_id.eq(panel)], scale)
        fold_ids = group.development_fold.to_numpy()
        observed = group.observed_shift.to_numpy()
        for feature_half, feature_set, other_set in (("A", half_a, half_b), ("B", half_b, half_a)):
            for position, seed in enumerate(range(4500, 4510)):
                x = feature_set[:, position]
                same_sum = scale * x[:, 0]
                opposite_sum = scale * other_set[:, position, 0]
                same_residual = observed - same_sum
                opposite_residual = observed - opposite_sum
                correction = np.full(len(group), np.nan)
                for fold in range(1, 6):
                    held = fold_ids == fold
                    estimate, _ = fit_ridge_fold(x[~held], same_residual[~held] / scale, x[held])
                    correction[held] = estimate * scale
                if not np.isfinite(correction).all():
                    raise ValueError("Every pair must have one finite held-out correction per rotation.")

                identifiers = {"panel_id": panel, "seed": seed, "feature_half": feature_half}
                pair_rows = group[keys].copy()
                for name, value in identifiers.items():
                    pair_rows[name] = value
                pair_rows = pair_rows.assign(scale=scale, observed_double_log2=observed,
                                             same_parent_sum_log2=same_sum, opposite_parent_sum_log2=opposite_sum,
                                             heldout_correction_log2=correction, same_residual_log2=same_residual,
                                             opposite_residual_log2=opposite_residual)
                predictions.append(pair_rows)
                metrics = {**identifiers, "n_pairs": len(group)}
                for name, residual in (("same", same_residual), ("opposite", opposite_residual)):
                    metrics[name + "_spearman"] = target_rank_correlation(pd.Series(correction), pd.Series(residual))
                    metrics[name + "_pearson"] = pd.Series(correction).corr(pd.Series(residual))
                    for model, error in (("addition", residual), ("corrected", residual - correction)):
                        mae = np.mean(np.abs(error))
                        metrics[f"{name}_{model}_mae_log2"] = mae
                        metrics[f"{name}_{model}_mae_standardized"] = mae / scale
                    gain = metrics[f"{name}_addition_mae_log2"] - metrics[f"{name}_corrected_mae_log2"]
                    metrics[f"{name}_gain_log2"] = gain
                    metrics[f"{name}_gain_standardized"] = gain / scale
                for statistic in ("spearman", "pearson"):
                    metrics["same_minus_opposite_" + statistic] = metrics["same_" + statistic] - metrics["opposite_" + statistic]
                rotations.append(metrics)
    rotations = pd.DataFrame(rotations)
    tidy = rotations.drop(columns="n_pairs").melt(id_vars=["panel_id", "seed", "feature_half"],
                                                  var_name="metric", value_name="estimate")
    summary = tidy.groupby(["panel_id", "metric"], sort=False).estimate.agg(
        n_rotations="size", n_defined="count", median="median", minimum="min", maximum="max",
    ).reset_index()
    return {"predictions": pd.concat(predictions, ignore_index=True), "rotations": rotations, "summary": summary}
