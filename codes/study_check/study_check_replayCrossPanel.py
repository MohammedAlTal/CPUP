import json

import pandas as pd

from ..cross_panel_review.review_cross_panel import review_cross_panel
from .check_replay_tables import check_replay_tables


def replay_cross_panel(root, output):
    """Reconstruct the primary cross-panel forecasts and evaluate archived predictions for both screens."""
    review_cross_panel(root, output)
    files = ["overall.csv", "primary-breakdown.csv", "primary-correlations.csv", "primary-events.csv",
             "parent-sensitivity.csv", "pair-errors.csv.gz"]
    check_replay_tables(output, root / "results/cross_panel_review", files)
    scores = pd.read_csv(output / "overall.csv")
    rows = scores.loc[scores.model.eq("ensemble") & scores.scenario.eq("mixed") &
                      scores.seed.eq(scores.dataset.map({"norman": 4480, "wessels": 4500}))]
    fields = ["dataset", "n_pairs", "singles_mae", "measured_mae", "absolute_gain", "ci_low", "ci_high"]
    return {"source": "Independent primary refits from disjoint-cell measurements; archived sensitivity forecasts",
            "replay_checks": json.loads((output / "model-replay.json").read_text()),
            "scores": rows[fields].to_dict("records")}
