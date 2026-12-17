from itertools import combinations

import numpy as np
import pandas as pd

from .target_rank_correlation import target_rank_correlation


def program_co_response_tables(responses: pd.DataFrame, panels: dict) -> pd.DataFrame:
    """Correlate the measured scores of each pair of programs across the same single activations."""
    scored = [p for p in panels["panels"] if p["role"] in {"primary", "exploratory"}]
    roles = {p["id"]: p["role"] for p in scored}
    if set(responses["panel_id"]) != set(roles) or not responses["panel_id"].map(roles).equals(responses["role"]):
        raise ValueError("Measured panel IDs and roles must match the signed scored panels.")
    scores = responses.pivot(index="target", columns="panel_id", values="score").sort_index()
    if len(scores) < 2 or not np.isfinite(scores.to_numpy()).all():
        raise ValueError("Every single target needs a finite full-data score for every panel.")
    records = []
    for a, b in combinations(roles, 2):
        records.append({
            "panel_a": a, "role_a": roles[a], "panel_b": b, "role_b": roles[b],
            "comparison": "primary" if roles[a] == roles[b] == "primary" else "exploratory",
            "n_targets": len(scores), "spearman": target_rank_correlation(scores[a], scores[b]),
        })
    return pd.DataFrame(records)
