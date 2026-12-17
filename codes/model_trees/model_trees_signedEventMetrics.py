import numpy as np
import pandas as pd

from .label_large_events import MODELS


def signed_event_metrics(labels):
    """Count correct signed calls and distinguish newly recovered events from ones lost to the tree."""
    events, overlap = [], []
    for role, rows in labels.groupby("role"):
        for direction in ["above", "below"]:
            observed = rows.observed_direction.eq(direction)
            correct = {}
            for model in MODELS:
                predicted = rows[model + "_direction"].eq(direction)
                hit = observed & predicted
                n_obs, n_pred, n_hit = int(observed.sum()), int(predicted.sum()), int(hit.sum())
                events.append({"role": role, "model": model, "direction": direction, "n_pair_programs": len(rows),
                               "n_observed": n_obs, "n_predicted": n_pred, "true_positives": n_hit,
                               "false_positives": n_pred - n_hit, "false_negatives": n_obs - n_hit,
                               "n_observed_pairs": rows.loc[observed, "pair_id"].nunique(),
                               "n_true_positive_pairs": rows.loc[hit, "pair_id"].nunique(),
                               "precision": n_hit / n_pred if n_pred else np.nan,
                               "recall": n_hit / n_obs if n_obs else np.nan})
                correct[model] = hit
            new = correct["nonlinear"] & ~correct["calibrated"]
            lost = correct["calibrated"] & ~correct["nonlinear"]
            overlap.append({"role": role, "direction": direction, "both_correct": int((correct["calibrated"] & correct["nonlinear"]).sum()),
                            "nonlinear_only": int(new.sum()), "calibrated_only": int(lost.sum()),
                            "neither_correct": int((observed & ~correct["calibrated"] & ~correct["nonlinear"]).sum()),
                            "pairs_with_new_hits": rows.loc[new, "pair_id"].nunique(),
                            "pairs_with_lost_hits": rows.loc[lost, "pair_id"].nunique()})
    return pd.DataFrame(events), pd.DataFrame(overlap)
