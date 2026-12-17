import pandas as pd

from ..program_event_checks.summarize_event_halves import summarize_event_halves
from ..program_events.evaluate_program_events import evaluate_program_events
from .check_replay_tables import check_replay_tables


def replay_events(root, output):
    """Refit the three event predictors using the frozen pair folds and training-only thresholds."""
    evaluate_program_events(root, output)
    reference = root / "results/program_event_forecasts"
    tables = ["predictions.csv.gz", "thresholds.csv", "metrics.csv", "contrasts.csv",
              "program-scores.csv", "target-deletions.csv", "fold-scores.csv"]
    check_replay_tables(output, reference, tables)
    half_source = root / "results/program_event_checks"
    half_output = output / "cell-halves"
    half_output.mkdir()
    for screen in ["norman", "wessels"]:
        name = f"{screen}-halves.npz"
        (half_output / name).symlink_to(half_source / name)
    summarize_event_halves(root, half_output)
    half_tables = ["event-repeatability.csv", "near-addition-bands.csv", "program-technical-checks.csv"]
    check_replay_tables(half_output, half_source, half_tables)
    scores = pd.read_csv(output / "metrics.csv")
    fields = ["screen", "model", "events", "candidates", "prevalence", "precision", "recall", "average_precision"]
    return {"source": "Fresh event fits on 104 Norman and 136 Wessels development pairs",
            "matched_tables": tables, "scores": scores[fields].to_dict("records"),
            "technical_replay": "Regenerated tables from archived single and double half-cell measurements",
            "technical_tables": half_tables}
