import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

from .fit_pca_pilot import fit_pca_pilot
from .plot_pca_readout import plot_pca_readout
from .plot_pca_relationships import plot_pca_relationships
from .prepare_pca_inputs import prepare_pca_inputs
from .response_figure_style import FIGURE_STYLE
from .summarize_pca_pilot import summarize_pca_pilot


def rna_pca_analysis(data_dir: Path, review_dir: Path, work_dir: Path, output_dir: Path) -> Path:
    """Measure four programs, predict held-out single targets from PCA and publish the six relationships."""
    data_dir, review_dir, work_dir, output_dir = map(Path, (data_dir, review_dir, work_dir, output_dir))
    if output_dir.resolve() in {path.resolve() for path in (data_dir, review_dir, work_dir)}:
        raise ValueError("Choose a results directory separate from the input and working caches.")
    inputs = prepare_pca_inputs(data_dir, review_dir, work_dir)
    cells, scores = inputs["cells"], inputs["scores"]
    fits = fit_pca_pilot(inputs["counts"], cells, scores)
    summaries = summarize_pca_pilot(cells, scores, fits["cell_predictions"])
    tables = {
        "cells": cells, "genes": inputs["genes"], "marker_coverage": inputs["marker_coverage"],
        "ucell_scores": scores.assign(barcode=cells["barcode"].to_numpy())[
            ["barcode", *scores.columns]], **fits, **summaries,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        (stage / "figures").mkdir()
        for name, table in tables.items():
            compact = name in {"genes", "cell_predictions", "ucell_scores"}
            filename = name.replace("_", "-") + (".csv.gz" if compact else ".csv")
            compression = {"method": "gzip", "mtime": 0} if compact else None
            table.to_csv(stage / filename, index=False, float_format="%.13g", compression=compression)
        with matplotlib.rc_context(FIGURE_STYLE):
            figures = {
                "program-relationships": plot_pca_relationships(summaries["program_relationships"]),
                "program-readout": plot_pca_readout(summaries["program_metrics"]),
            }
            for name, figure in figures.items():
                for ext in ("png", "svg"):
                    metadata = {"Software": "CDSE"} if ext == "png" else {"Creator": "CDSE", "Date": None}
                    figure.savefig(stage / "figures" / f"{name}.{ext}", dpi=180, metadata=metadata)
                figure.clear()
        hashes = {p.relative_to(stage).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in sorted(stage.rglob("*")) if p.is_file()}
        manifest = {
            "version": "norman-rna-pca-pilot-v1", "provenance": inputs["provenance"],
            "observations": "Norman single activations and S control cells only.",
            "endpoint": "Lane-matched shift in mean per-cell UCell score on the shared gene background.",
            "prediction": "Ridge readout of 32 centered expression PCs, grouped by held-out gene target.",
            "scale": "Library-normalize shared-gene counts to 10,000 per cell and apply log1p before PCA.",
            "validation": "Five outer target folds; tune ridge in three training-only target folds.",
            "inner_selection": "Minimize squared error, equally weighting programs and held-out targets.",
            "ridge_grid": [0.1, 1.0, 10.0], "pca_seed": 4485,
            "table_rows": {k: len(v) for k, v in tables.items()},
            "packages": {k: version(k) for k in ("numpy", "pandas", "scipy", "matplotlib", "scikit-learn", "pyucell")},
            "python": platform.python_version(), "sha256": hashes,
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for filename in [*hashes, "manifest.json"]:
            dest = output_dir / filename
            dest.parent.mkdir(parents=True, exist_ok=True)
            (stage / filename).replace(dest)
    return output_dir / "manifest.json"
