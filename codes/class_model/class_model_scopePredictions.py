import numpy as np

from .feature_block import feature_block
from .ridge_coefficients import ridge_coefficients


def scope_predictions(base, components, target, train, held):
    """Fit training-only ridge and calibrated sum, then score full parents and their disjoint half differences."""
    residual = target[train] - base[0, train, :, 0]
    x_train = feature_block(base[0, train], None if components is None else components[0, train])
    params = ridge_coefficients(x_train, residual)
    center, divisor, intercept, slopes = params
    raw_slopes = slopes / divisor
    raw_intercept = intercept - np.sum(center * raw_slopes, axis=1)
    single_x = feature_block(base[0, held], None if components is None else components[0, held])
    q = np.einsum("npd,pd->np", single_x, raw_slopes) + raw_intercept
    # The original ensemble uses A-B differences of the final forecasts; intercepts cancel exactly.
    diff_base = base[1::2, held] - base[2::2, held]
    diff_extra = None if components is None else components[1::2, held] - components[2::2, held]
    q_diff = np.einsum("snpd,pd->snp", feature_block(diff_base, diff_extra), raw_slopes)
    s_center, s_divisor, s_intercept, s_slopes = ridge_coefficients(x_train[:, :, :1], residual)
    calibrated = base[0, held, :, 0] + s_intercept + ((single_x[:, :, 0] - s_center[:, 0]) /
                                                       s_divisor[:, 0]) * s_slopes[:, 0]
    add_train = base[0, train, :, 0]
    squared = (add_train**2).sum(axis=0)
    v1 = np.divide((add_train*target[train]).sum(axis=0), squared, out=np.ones_like(squared), where=squared > 0)
    return {"rows": np.flatnonzero(held), "q": q, "q_diff": q_diff, "calibrated_sum": calibrated,
            "v1_slope": np.clip(v1, 0, 2), "params": params, "sum_params": (s_center, s_divisor, s_intercept, s_slopes)}
