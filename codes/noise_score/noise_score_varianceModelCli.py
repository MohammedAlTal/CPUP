import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import numpy as np

from .fit_ridge_fold import RIDGE_PENALTY
from .fit_variance_fold import DEPTH_CHECKS, PLANNED_DEPTH
from .plot_variance_accuracy import plot_variance_accuracy
from .plot_variance_calibration import plot_variance_calibration
from .plot_variance_example import plot_variance_example
from .response_figure_style import FIGURE_STYLE
from .v1_release_files import v1_release_files
from .variance_contrasts import variance_contrasts
from .variance_inputs import variance_inputs
from .variance_losses import LEVELS
from .variance_predictions import variance_predictions
from .variance_summary import variance_summary
from .variance_training_weights import PRECISION_CAP, VARIANCE_FLOOR


def variance_model_cli():
    """Fit both uncertainty models, check the historical ridge and export paired development results."""
    parser = argparse.ArgumentParser(description="Evaluate fixed and variable variance on 104 Norman development pairs.")
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/variance_model"))
    args = parser.parse_args()
    inputs, archived, hashes = variance_inputs(args.results_dir)
    tables = variance_predictions(inputs, archived)
    predictions = tables["predictions"]
    keys = ["target_a", "target_b", "panel_id", "development_fold"]
    reference = predictions.merge(archived[[*keys, "ridge"]], on=keys, validate="one_to_one")
    discrepancy = (reference.fixed * reference.scale - reference.ridge).abs().max()
    if len(reference) != 416 or not discrepancy < 1e-12:
        raise ValueError("The fixed-variance mean must reproduce every v1 development ridge forecast.")
    tables.update(variance_summary(predictions, tables["folds"]))
    tables.update(variance_contrasts(tables["scores"]))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as scratch, mpl.rc_context(FIGURE_STYLE):
        stage = Path(scratch)
        for name, frame in tables.items():
            frame.to_csv(stage / f"{name}.csv", index=False, float_format="%.13g")
        figures = {"accuracy": plot_variance_accuracy(tables["summary"], predictions),
                   "calibration": plot_variance_calibration(tables["summary"]),
                   "example": plot_variance_example(tables["scores"])}
        for name, figure in figures.items():
            figure.savefig(stage / f"{name}.png", dpi=400, metadata={"Software": "CDSE"})
            figure.savefig(stage / f"{name}.svg", metadata={"Creator": "CDSE", "Date": None})
            figure.clear()
        receipt = {
            "input_sha256": hashes, "output_sha256": v1_release_files(stage),
            "rows": {name: len(frame) for name, frame in tables.items()},
            "cohort": "104 development pairs, four signed programs, original five folds",
            "mean": "Sum of scaled parent responses plus ridge on sum, absolute difference and product",
            "ridge_penalty": RIDGE_PENALTY, "maximum_ridge_difference_log2": float(discrepancy),
            "measurements": "300 shared cell bootstrap draws of singles and doubles with disjoint S and D pools",
            "variance_floor": VARIANCE_FLOOR, "precision_cap_multiple_of_median": PRECISION_CAP,
            "dispersion": "Inner out-of-fold MSE for fixed. Subtract parent and double variance for variable remainder.",
            "expected_double_variance": "Training-only nonnegative intercept and inverse-depth slope",
            "primary_planned_cells": PLANNED_DEPTH, "depth_scenarios": DEPTH_CHECKS,
            "coverage_percent": LEVELS, "intervals": "Marginal Gaussian prediction intervals for observed RNA",
            "units": "Predictions and losses use single RMS units except columns ending in _log2. Variances use squared units.",
            "contrasts": "Variable minus fixed, 10000 paired resamples of 104 pairs, seed 4532. Fits held fixed.",
            "numpy": np.__version__,
        }
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*receipt["output_sha256"], "manifest.json"]:
            (stage / name).replace(args.output_dir / name)
    print((args.output_dir / "manifest.json").resolve())


if __name__ == "__main__":
    variance_model_cli()
