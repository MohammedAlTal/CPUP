import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import pandas as pd

from .add_single_responses import add_single_responses
from .evaluate_development_addition import evaluate_development_addition
from .measure_development_doubles import measure_development_doubles
from .plot_development_addition_examples import plot_development_addition_examples
from .plot_development_addition_metrics import plot_development_addition_metrics
from .response_figure_style import FIGURE_STYLE


def development_addition_analysis(
    data_dir: Path, split_dir: Path, panel_path: Path, single_dir: Path, output_dir: Path,
    chunk_size: int = 500_000,
) -> dict[str, Path]:
    """Sum the frozen single responses, measure development doubles and publish the baseline comparison."""
    data_dir, split_dir, panel_path = Path(data_dir), Path(split_dir), Path(panel_path)
    single_dir, output_dir = Path(single_dir), Path(output_dir)
    if output_dir.resolve() in {p.resolve() for p in (data_dir, split_dir, single_dir, panel_path.parent)}:
        raise ValueError("Choose an output directory separate from the inputs.")
    paths = {"pairs.csv": split_dir / "pairs.csv", "panels.json": panel_path,
             "responses.csv": single_dir / "responses.csv"}
    approved = {
        "pairs.csv": "fe490d631cd554bb6b6f3ac3565550753de28a14f8f4cbf04114c7beee72ef7e",
        "panels.json": "708cc4e0ca9a42891f8551cd4189fc377eb55e3998cd3d59060960ea27c4275c",
        "responses.csv": "2a1e52f5d9384940b0460f857e645a102fed7a87c3ed068f958fddd232eb0cee",
    }
    for name, path in paths.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != approved[name]:
            raise ValueError(f"Input differs from the published baseline release: {name}")
    panels = json.loads(panel_path.read_bytes())
    pairs = pd.read_csv(paths["pairs.csv"], dtype={"development_fold": "Int64"})
    singles = pd.read_csv(paths["responses.csv"])
    predictions, scales = add_single_responses(pairs, singles, panels)
    forecasts = predictions.loc[predictions["split"].eq("test")].drop(columns="development_fold")

    measured, provenance = measure_development_doubles(data_dir, split_dir, panel_path, chunk_size)
    evaluation = evaluate_development_addition(predictions, measured["development_labels"], scales)
    tables = {
        "development-labels.csv": measured["development_labels"],
        "development-marker-effects.csv": measured["development_marker_effects"],
        "development-lane-counts.csv": measured["development_lane_counts"],
        "development-addition.csv": evaluation["development_comparisons"],
        "locked-test-addition.csv": forecasts, "single-score-scales.csv": scales,
        "development-metrics.csv": evaluation["development_metrics"],
        "development-pair-errors.csv": evaluation["development_pair_errors"],
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        (stage / "figures").mkdir()
        for name, frame in tables.items():
            frame.to_csv(stage / name, index=False, float_format="%.15g", lineterminator="\n")
        with matplotlib.rc_context(FIGURE_STYLE):
            plots = {
                "addition-errors": plot_development_addition_metrics(evaluation["development_metrics"]),
                "addition-examples": plot_development_addition_examples(
                    evaluation["development_comparisons"], evaluation["development_pair_errors"]),
            }
            for stem, figure in plots.items():
                for ext in ("png", "svg"):
                    metadata = {"Software": "CDSE"} if ext == "png" else {"Creator": "CDSE", "Date": None}
                    figure.savefig(stage / "figures" / f"{stem}.{ext}", dpi=180, metadata=metadata)
                figure.clear()
        hashes = {p.relative_to(stage).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in sorted(stage.rglob("*")) if p.is_file()}
        previous_forecast = output_dir / "locked-test-addition.csv"
        if (previous_forecast.is_file() and
                hashlib.sha256(previous_forecast.read_bytes()).hexdigest() != hashes["locked-test-addition.csv"]):
            raise ValueError("The saved locked-test forecast differs. Use a new output directory for a new version.")
        manifest = {
            "version": "norman-development-addition-v1", "pair_split": "norman-pairs-v1",
            "panel_version": "k562-review-v1", "input_sha256": approved,
            "measurement": provenance, "pseudocount_cpm": 0.05,
            "prediction": "Sum of the two measured S-referenced single shifts, in native log2 units.",
            "residual": "D-referenced observed double shift minus the sum of its two single shifts.",
            "scaling": "Per-panel RMS of equally weighted eligible single-target scores (minimum 30 cells), floor 0.05.",
            "evaluation": "Equal average of standardized absolute errors across four panels, then across development pairs.",
            "observed_partition": "development", "locked_test_contents": "Parent scores and additive forecast only.",
            "fitted_parameters": 0, "table_rows": {k: len(v) for k, v in tables.items()},
            "python": platform.python_version(),
            "packages": {k: version(k) for k in ("numpy", "pandas", "matplotlib")},
            "output_sha256": hashes,
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name in [*hashes, "manifest.json"]:
            (output_dir / name).parent.mkdir(parents=True, exist_ok=True)
            (stage / name).replace(output_dir / name)
    return {name: output_dir / name for name in [*hashes, "manifest.json"]}
