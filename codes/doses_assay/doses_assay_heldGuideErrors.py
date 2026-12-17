import numpy as np


def held_guide_errors(dose, response):
    """Fit both two-parameter curves on the other guides and evaluate each held guide once."""
    dose, response = np.asarray(dose), np.asarray(response)
    if dose.shape != response.shape or dose.ndim != 1 or len(dose) < 4 or not np.isfinite([dose, response]).all():
        raise ValueError("Expected at least four complete guide contrasts.")
    forecasts = np.zeros((len(dose), 2))
    for held in range(len(dose)):
        keep = np.arange(len(dose)) != held
        scale = np.quantile(np.abs(dose[keep]), .9)
        if scale <= 0 or np.ptp(dose[keep]) == 0:
            raise ValueError("Training guide dosages do not support a curve.")
        for j, x in enumerate((dose, np.tanh(dose / scale))):
            design = np.column_stack([np.ones(len(x)), x])
            coef = np.linalg.lstsq(design[keep], response[keep], rcond=None)[0]
            forecasts[held, j] = design[held] @ coef
    return np.abs(forecasts - response[:, None]).mean(axis=0)
