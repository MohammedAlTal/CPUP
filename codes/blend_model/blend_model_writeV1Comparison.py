from pathlib import Path

import matplotlib
import pandas as pd

from .evaluate_ensemble import evaluate_ensemble
from .plot_ensemble_pair_gains import plot_ensemble_pair_gains
from .plot_ensemble_performance import plot_ensemble_performance
from .plot_ensemble_relationships import plot_ensemble_relationships
from .response_figure_style import FIGURE_STYLE


def write_v1_comparison(predictions: pd.DataFrame, labels: pd.DataFrame, directory: Path, cohort: str) -> None:
    """Score the same predictions against one label table and save the paired comparisons and figures."""
    tables = evaluate_ensemble(predictions, labels)
    directory.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(directory / (name.replace("_", "-") + ".csv"), index=False, float_format="%.15g")
    figures_dir = directory / "figures"
    figures_dir.mkdir(exist_ok=True)
    with matplotlib.rc_context(FIGURE_STYLE):
        figures = {
            "program-relationships": plot_ensemble_relationships(tables["program_relationships"], cohort),
            "model-errors": plot_ensemble_performance(tables["model_metrics"], cohort),
        }
        if cohort == "Locked test":
            figures["pair-gains"] = plot_ensemble_pair_gains(tables["pair_errors"], cohort)
        for name, figure in figures.items():
            for ext in ("png", "svg"):
                metadata = {"Software": "CDSE"} if ext == "png" else {"Date": None, "Creator": "CDSE"}
                figure.savefig(figures_dir / f"{name}.{ext}", dpi=180, metadata=metadata)
            figure.clear()
