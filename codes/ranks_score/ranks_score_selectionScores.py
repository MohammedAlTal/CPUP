import numpy as np
import pandas as pd


def selection_scores(center, variance):
    """Describe two aligned error vectors and their paired difference."""
    center, variance = np.asarray(center), np.asarray(variance)
    gain = variance - center
    percent = np.full(gain.shape, np.nan)
    np.divide(100 * gain, variance, out=percent, where=variance > 0)
    return pd.DataFrame({"variance_mae": variance, "center_mae": center,
                         "variance_minus_center": gain, "gain_pct_vs_variance": percent})
