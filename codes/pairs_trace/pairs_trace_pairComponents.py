import numpy as np


def pair_components(margin, group_margin, folds, n_programs):
    """Allocate the exact stratified-bootstrap variance and recompute the mean and SE without each scored pair."""
    n = len(folds)
    values = np.column_stack((margin, group_margin))
    if len(values) != n or not np.isfinite(values).all() or n_programs < 1:
        raise ValueError("Expected finite program and group margins for every scored pair.")
    centered = np.empty_like(values, dtype=float)
    change_mean = np.empty_like(centered)
    change_variance = np.empty_like(centered)
    for fold in np.unique(folds):
        mask = folds == fold
        size = int(mask.sum())
        if size < 2:
            raise ValueError("At least two scored pairs per fold are needed for omission.")
        shifted = values[mask] - values[mask][0]
        residual = shifted - shifted.mean(axis=0)
        centered[mask] = residual
        # Keep this fold's original mass after removing one of its scoring outcomes.
        change_mean[mask] = -(size / n) * residual / (size - 1)
        ss = np.square(residual).sum(axis=0)
        retained_ss = ss - size / (size - 1) * np.square(residual)
        change_variance[mask] = (size / (size - 1))**2 * retained_ss / n**2 - ss / n**2

    variance_parts = np.square(centered) / n**2
    program_variance, group_variance = variance_parts.sum(axis=0)
    covariance_parts = centered[:, 0] * centered[:, 1] / (n_programs * n**2)
    omitted_variance = variance_parts.sum(axis=0) + change_variance
    if np.any(omitted_variance < -1e-14):
        raise ValueError("Omission produced a negative variance.")
    omitted_se = np.sqrt(np.maximum(omitted_variance, 0))
    return dict(program_margin=margin, group_pair_margin=group_margin,
                fold_centered_margin=centered[:, 0], group_fold_centered_margin=centered[:, 1],
                variance_component=variance_parts[:, 0],
                variance_share_pct=100 * variance_parts[:, 0] / program_variance if program_variance else np.nan,
                group_cov_component=covariance_parts,
                group_cov_share_pct=100 * covariance_parts / group_variance if group_variance else np.nan,
                omission_delta_margin=change_mean[:, 0], omission_program_margin=margin.mean() + change_mean[:, 0],
                omission_delta_group_margin=change_mean[:, 1],
                omission_group_margin=group_margin.mean() + change_mean[:, 1],
                omission_program_se=omitted_se[:, 0], omission_group_se=omitted_se[:, 1])
