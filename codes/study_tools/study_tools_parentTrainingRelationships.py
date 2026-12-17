from itertools import combinations

import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .parent_training_errors import MODELS


def parent_training_relationships(predictions):
    """Compare all six program rank associations on matched out-of-fold double forecasts."""
    wide = predictions.pivot(index=["target_a", "target_b"], columns="panel_id",
                             values=["observed_shift", *MODELS])
    ranks = {column: wide[column].rank().corr() for column in ["observed_shift", *MODELS]}
    rows = []
    for a, b in combinations(PRIMARY_PROGRAMS, 2):
        measured = ranks["observed_shift"].loc[a, b]
        for model in MODELS:
            predicted = ranks[model].loc[a, b]
            rows.append({"program_a": a, "program_b": b, "model": model, "n_pairs": len(wide),
                         "observed_rho": measured, "predicted_rho": predicted,
                         "absolute_gap": abs(predicted - measured)})
    return pd.DataFrame(rows)
