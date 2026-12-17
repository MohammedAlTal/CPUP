import numpy as np

from ..family_models.feature_block import feature_block


def frozen_forecasts(base, components, scale, params, calibrated, weights):
    """Apply the frozen source feature means, divisors, intercepts, coefficients and ensemble weights."""
    x = feature_block(base[0], components[0])
    mean, divisor, intercept, slopes = params
    q = intercept + np.einsum("npd,pd->np", (x-mean)/divisor, slopes)
    cmean, cdiv, cint, cbeta = calibrated
    additive = base[0, :, :, 0]
    qsum = cint + (additive-cmean[:,0])/cdiv[:,0]*cbeta[:,0]
    return {"addition": additive*scale, "calibrated_sum": (additive+qsum)*scale,
            "ridge": (additive+q)*scale, "ensemble": (additive+q*weights)*scale}
