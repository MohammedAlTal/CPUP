import pandas as pd

from ..selection_control.fit_selection_control import fit_selection_control
from ..selection_control.fit_wessels_selection import fit_wessels_selection
from ..selection_control.verify_selection_fits import verify_selection_fits
from ..selection_review.summarize_selection import summarize_selection
from ..selection_review.summarize_wessels_selection import summarize_wessels_selection
from .check_replay_tables import check_replay_tables


def replay_selection(root, output):
    """Refit both selection rules and the 499 matched partitions on each screen's whole-target splits."""
    archive = root / "results"
    audits = {}
    files = ["overall.csv", "draw-scores.csv", "pair-scores.csv", "target-scores.csv",
             "target-deletions.csv", "program-scores.csv"]
    for screen, fit in [("norman", fit_selection_control), ("wessels", fit_wessels_selection)]:
        fits, review = output / screen / "fits", output / screen / "review"
        fit(root, fits)
        audits[screen] = verify_selection_fits(root, fits, screen=screen)
        if screen == "norman":
            summarize_selection(fits / "selection-errors.npz", review)
            check_replay_tables(review, archive / "selection_review", files)
        else:
            summarize_wessels_selection(root, fits / "selection-errors.npz", review)
            check_replay_tables(review, archive / "wessels_selection_review", [*files, "screen-comparison.csv"])
    summary = pd.read_csv(review / "screen-comparison.csv")
    fields = ["screen", "n_pairs", "variance_mae", "center_mae", "variance_minus_center",
              "pair_bootstrap_low", "pair_bootstrap_high"]
    return {"source": "Within-screen refits from stored single and development-double measurements",
            "independent_checks": audits, "scores": summary[fields].to_dict("records")}
