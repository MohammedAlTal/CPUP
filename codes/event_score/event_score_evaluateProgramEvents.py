"""Evaluate held-out departures from addition across the two 32-program development screens."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .fit_event_fold import MODELS
from .forecast_program_events import forecast_program_events
from .paired_event_contrasts import paired_event_contrasts
from .plot_event_recovery import plot_event_recovery
from .summarize_event_calls import summarize_event_calls


def evaluate_program_events(root, output_dir):
    """Generate out-of-fold scores, evaluate the registered comparisons, and draw the precision–recall curves."""
    output_dir = Path(output_dir)
    predictions, thresholds, contrasts = [], [], []
    metrics, program_scores, deletion_scores, fold_scores = [], [], [], []
    for screen in ("Norman", "Wessels"):
        data, cuts = forecast_program_events(root, screen)
        predictions.append(data)
        thresholds.append(cuts)
        contrasts.append(paired_event_contrasts(data))
        for model in MODELS:
            key = {"screen": screen, "model": model}
            metrics.append(dict(**key, **summarize_event_calls(data, model, within_pair=True)))
            for fold, group in data.groupby("fold"):
                fold_scores.append(dict(**key, fold=fold, **summarize_event_calls(group, model)))
            for program, group in data.groupby("program"):
                program_scores.append(dict(**key, program=program, **summarize_event_calls(group, model)))
            for parent in sorted(set(data.target_a) | set(data.target_b)):
                group = data.loc[data.target_a.ne(parent) & data.target_b.ne(parent)]
                deletion_scores.append(dict(**key, omitted_target=parent, **summarize_event_calls(group, model)))
    outputs = {"predictions.csv.gz": pd.concat(predictions), "thresholds.csv": pd.concat(thresholds),
               "metrics.csv": pd.DataFrame(metrics), "contrasts.csv": pd.concat(contrasts),
               "program-scores.csv": pd.DataFrame(program_scores), "target-deletions.csv": pd.DataFrame(deletion_scores),
               "fold-scores.csv": pd.DataFrame(fold_scores)}
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        for name, table in outputs.items():
            compression = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
            table.to_csv(stage / name, index=False, float_format="%.14g", compression=compression)
        plot_event_recovery(outputs["predictions.csv.gz"], outputs["metrics.csv"], stage / "figures")
        (output_dir / "figures").mkdir(exist_ok=True)
        for path in stage.rglob("*"):
            if path.is_file():
                path.replace(output_dir / path.relative_to(stage))
    return outputs["metrics.csv"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path, default=Path("results/program_event_forecasts"))
    args = parser.parse_args()
    evaluate_program_events(args.root, args.output_dir)
