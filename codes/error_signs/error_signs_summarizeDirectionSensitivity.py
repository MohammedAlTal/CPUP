import numpy as np
import pandas as pd


def summarize_direction_sensitivity(frame):
    """Average error within each contributing pair and count observed and predicted signed events."""
    estimates, events = [], []
    for role, rows in frame.groupby("role"):
        for check, select, evaluate in [("above_single_noise", "full", "full"), ("large_departures", "full", "full"),
                                        ("crossed_cells", "A", "B"), ("crossed_cells", "B", "A")]:
            part = rows.copy()
            if check == "above_single_noise":
                part = part.loc[~part.small_parent].copy()
            part["size"] = "all"
            if check == "large_departures":
                part["size"] = np.where(part.departure_full.abs() > part.large_cutoff, "large", "other")
            part["parent_direction"] = part[f"parents_{select}"]
            part["double_direction"] = part[f"direction_{select}"]
            part["sign_repeated"] = part.double_direction.eq(part[f"direction_{evaluate}"])
            part["parents_repeated"] = part.parent_direction.eq(part[f"parents_{evaluate}"])
            part["signed_miss"] = part[f"miss_{evaluate}"]
            part["calibrated_mae"] = part.signed_miss.abs()
            part["addition_mae"] = part[f"departure_{evaluate}"].abs()
            metrics = ["calibrated_mae", "addition_mae", "signed_miss", "sign_repeated", "parents_repeated"]
            for labels in [["size"], ["size", "parent_direction", "double_direction"]]:
                for key, group in part.groupby(labels):
                    pair_means = group.groupby("pair_id")[metrics].mean()
                    record = dict(zip(labels, key if isinstance(key, tuple) else (key,)))
                    estimates.append({"check": check, "role": role, "select_cells": select,
                                      "evaluate_cells": evaluate, "parent_direction": "all",
                                      "double_direction": "all", **record, "n_pairs": len(pair_means),
                                      "n_pair_programs": len(group), **pair_means.mean().to_dict()})
        for direction, sign in [("above", 1), ("below", -1)]:
            observed = sign * rows.departure_full > rows.large_cutoff
            predicted = sign * rows.correction_full > rows.large_cutoff
            hits = int((observed & predicted).sum())
            events.append({"role": role, "event_direction": direction, "n_pair_programs": len(rows),
                           "n_observed": int(observed.sum()), "n_predicted": int(predicted.sum()), "hits": hits,
                           "precision": hits / predicted.sum() if predicted.any() else np.nan,
                           "recall": hits / observed.sum() if observed.any() else np.nan})
    return pd.DataFrame(estimates), pd.DataFrame(events)
