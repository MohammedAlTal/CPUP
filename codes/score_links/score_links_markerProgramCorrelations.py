import numpy as np
import pandas as pd

from .target_rank_correlation import target_rank_correlation


def marker_program_correlations(responses: pd.DataFrame, marker_effects: pd.DataFrame, panels: dict) -> pd.DataFrame:
    """Correlate individual descriptive marker shifts with primary scores across matched single targets."""
    primary = [p["id"] for p in panels["panels"] if p["role"] == "primary"]
    primary_rows = responses.loc[responses["role"].eq("primary")]
    scores = primary_rows.pivot(index="target", columns="panel_id", values="score").sort_index()
    if set(scores.columns) != set(primary) or len(scores) < 2 or not np.isfinite(scores.to_numpy()).all():
        raise ValueError("Each target must have a finite score for every signed primary panel.")
    records = []
    for panel in panels["panels"]:
        if panel["role"] != "descriptive":
            continue
        rows = marker_effects.loc[marker_effects["panel_id"].eq(panel["id"])]
        markers = rows.pivot(index="target", columns="marker", values="log2_shift").sort_index()
        if not rows["role"].eq("descriptive").all() or set(markers.columns) != set(panel["markers"]):
            raise ValueError(f"Measured descriptive markers disagree with the signed panel {panel['id']}.")
        if not markers.index.equals(scores.index) or not np.isfinite(markers.to_numpy()).all():
            raise ValueError(f"Marker shifts in {panel['id']} must cover the same targets as the primary scores.")
        for marker in panel["markers"]:
            for peer in primary:
                records.append({
                    "descriptive_panel": panel["id"], "marker": marker, "primary_panel": peer,
                    "n_targets": len(scores), "spearman": target_rank_correlation(markers[marker], scores[peer]),
                })
    return pd.DataFrame.from_records(records)
