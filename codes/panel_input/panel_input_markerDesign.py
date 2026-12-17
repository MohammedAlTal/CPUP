import numpy as np
import pandas as pd


CENTERS = ("glycolytic_enzymes", "g1s_replication")


def marker_design(root, programs):
    """Keep the two shared center programs intact and remove their marker IDs from every hidden outcome."""
    register = pd.read_csv(root / "results/shared_panel_freeze/markers.csv")
    frame = register.loc[register.program_id.isin(programs)].copy()
    center = frame.program_id.isin(CENTERS)
    center_ids = set(frame.loc[center, "stable_gene_id"])
    if len(center_ids) != 13 or frame.stable_gene_id.nunique() != 749 or len(set(programs)) != 32:
        raise ValueError("The shared central or outcome register differs from the planned panel.")
    frame["panel_role"] = np.where(center, "observed", "hidden")
    frame["retained"] = center | ~frame.stable_gene_id.isin(center_ids)
    group_sum = (frame.weight * frame.retained).groupby(frame.program_id).transform("sum")
    frame["scoring_weight"] = frame.weight.where(frame.retained, 0.0) / group_sum
    kept = frame.loc[frame.retained]
    if kept.groupby("program_id").size().min() < 4 or set(kept.loc[kept.panel_role.eq("hidden"), "stable_gene_id"]) & center_ids:
        raise ValueError("Hidden RNA outcomes must retain at least four genes and have no center markers.")
    original = frame.pivot(index="stable_gene_id", columns="program_id", values="weight").fillna(0)[programs]
    weights = frame.pivot(index="stable_gene_id", columns="program_id", values="scoring_weight").fillna(0)[programs]
    np.testing.assert_allclose(weights.sum(), 1.0)
    return frame, original, weights
