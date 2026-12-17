"""Render the global and program-wise ablation figures from saved development predictions."""

import argparse
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")

from .plot_ablation_folds import plot_ablation_folds
from .plot_program_feature_gains import plot_program_feature_gains


def main():
    """Read the two result tables and render both figures as PNG and scalable SVG."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="Path to the CDSE repository")
    args = parser.parse_args()
    results = args.root / "results/program_ablation"
    predictions = pd.read_csv(results / "oof-predictions.csv")
    endpoints = pd.read_csv(args.root / "results/shared_panel_freeze/endpoints.csv")
    plot_ablation_folds(predictions, results / "figures")
    plot_program_feature_gains(predictions, endpoints, results / "figures")


if __name__ == "__main__":
    main()
