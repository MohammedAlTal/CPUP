import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import pandas as pd

from .cross_validate_ridge import cross_validate_ridge
from .plot_development_ridge_example import plot_development_ridge_example
from .plot_development_ridge_metrics import plot_development_ridge_metrics
from .response_figure_style import FIGURE_STYLE
from .summarize_development_ridge import summarize_development_ridge


def development_ridge_analysis(addition_dir: Path, split_dir: Path, output_dir: Path) -> dict[str, Path]:
    """Verify the frozen inputs, predict each development fold and save its ridge comparison."""
    addition_dir, split_dir, output_dir = map(Path, (addition_dir, split_dir, output_dir))
    if output_dir.resolve() in {addition_dir.resolve(), split_dir.resolve()}:
        raise ValueError("Choose an output directory separate from the frozen inputs.")
    inputs = {
        "development-addition.csv": addition_dir / "development-addition.csv",
        "single-score-scales.csv": addition_dir / "single-score-scales.csv",
        "pairs.csv": split_dir / "pairs.csv",
    }
    frozen_hashes = {
        "development-addition.csv": "1f4f41cdcd15d746361c93d162f12c20a14b3199e9db72839ebcbaf3c0f03d55",
        "single-score-scales.csv": "823e492e381c47eddda2d02d354e1b8af409ed69fa35a4bba9d2a2406e417be1",
        "pairs.csv": "fe490d631cd554bb6b6f3ac3565550753de28a14f8f4cbf04114c7beee72ef7e",
    }
    for name, path in inputs.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != frozen_hashes[name]:
            raise ValueError(f"File differs from the published development release: {name}")
    predictions, fits = cross_validate_ridge(
        pd.read_csv(inputs["development-addition.csv"]),
        pd.read_csv(inputs["pairs.csv"], dtype={"development_fold": "Int64"}),
        pd.read_csv(inputs["single-score-scales.csv"]),
    )
    summary = summarize_development_ridge(predictions)
    tables = {
        "oof-predictions.csv": predictions, "fold-fits.csv": fits,
        "program-metrics.csv": summary["program_metrics"], "pair-errors.csv": summary["pair_errors"],
        "fold-metrics.csv": summary["fold_metrics"],
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        (stage / "figures").mkdir()
        for name, frame in tables.items():
            frame.to_csv(stage / name, index=False, float_format="%.15g", lineterminator="\n")
        with matplotlib.rc_context(FIGURE_STYLE):
            plots = {
                "ridge-errors": plot_development_ridge_metrics(summary["program_metrics"]),
                "dusp9-snai1": plot_development_ridge_example(predictions),
            }
            for stem, figure in plots.items():
                for ext in ("png", "svg"):
                    metadata = {"Software": "CDSE"} if ext == "png" else {"Creator": "CDSE", "Date": None}
                    figure.savefig(stage / "figures" / f"{stem}.{ext}", dpi=180, metadata=metadata)
                figure.clear()
        hashes = {path.relative_to(stage).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
                  for path in sorted(stage.rglob("*")) if path.is_file()}
        manifest = {
            "version": "norman-development-ridge-v1",
            "input_sha256": frozen_hashes,
            "pair_split": "norman-pairs-v1",
            "scope": "Five-fold out-of-fold predictions for the 104 development pairs.",
            "model": "One ridge per training fold and primary program, with an unpenalized intercept.",
            "outcome": "Observed double shift minus parent sum, divided by the fixed single-response scale.",
            "features": ["scaled parent sum", "absolute scaled parent difference", "scaled parent product"],
            "feature_standardization": "Training mean and population SD, with divisor one for a constant feature.",
            "objective": "Mean squared training residual error plus 0.1 times the sum of squared slopes.",
            "prediction_units": "Native program log2 shift. Standardized errors use the fixed single-response scales.",
            "observed_partition": "development", "ridge_fits": len(fits),
            "table_rows": {name: len(frame) for name, frame in tables.items()},
            "python": platform.python_version(),
            "packages": {name: version(name) for name in ("numpy", "pandas", "matplotlib")},
            "output_sha256": hashes,
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name in [*hashes, "manifest.json"]:
            target = output_dir / name
            target.parent.mkdir(parents=True, exist_ok=True)
            (stage / name).replace(target)
    return {name: output_dir / name for name in [*hashes, "manifest.json"]}
