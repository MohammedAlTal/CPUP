import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import pandas as pd

from .edge_stability_estimates import edge_stability_estimates
from .edge_stability_figure import edge_stability_figure
from .response_figure_style import FIGURE_STYLE


INPUT_HASHES = {
    "scgpt/target-shifts.csv": "14f3508dae396e05e471d8aec0aa6889fa3d8cec759ff496e42e24a33ea63cfc",
    "rna_pca/half-shifts.csv": "0dd32ae7af2bf4ece76b2760628aac89b5ca835f1507a95bb1805bd3ac85d610",
}


def edge_stability_cli() -> None:
    """Check the frozen target shifts and export the six paired edge comparisons."""
    parser = argparse.ArgumentParser(description="Audit RNA, PCA and scGPT relationships on 105 single activations.")
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/edge_stability"))
    args = parser.parse_args()
    tables = {}
    for name, expected in INPUT_HASHES.items():
        path = args.results_dir / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"The frozen pilot input has changed: {name}")
        tables[path.name] = pd.read_csv(path)
    draws, seed = 5000, 4512
    estimates = edge_stability_estimates(tables["target-shifts.csv"], tables["half-shifts.csv"], draws, seed)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as scratch, mpl.rc_context(FIGURE_STYLE):
        stage = Path(scratch)
        estimates.to_csv(stage / "edge-estimates.csv", index=False, float_format="%.13g")
        figure = edge_stability_figure(estimates)
        for ext, metadata in (("png", {"Software": "CDSE"}), ("svg", {"Creator": "CDSE", "Date": None})):
            figure.savefig(stage / f"edge-contrasts.{ext}", dpi=400, metadata=metadata)
        figure.clear()
        hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(stage.iterdir())}
        manifest = {
            "input_sha256": INPUT_HASHES, "output_sha256": hashes,
            "seed": seed, "draws": draws, "targets": 105, "program_pairs": 6,
            "interval": "Paired percentile bootstrap over targets with replacement, 2.5% and 97.5% quantiles.",
            "conditioned_on": "Frozen readouts, measured cells, target folds and shared lane-specific control means.",
            "partial": "Rank association adjusted for the other two programs within each source.",
            "opposite": "Average of RNA correlations A-left with B-right and B-left with A-right.",
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*hashes, "manifest.json"]:
            (stage / name).replace(args.output_dir / name)
    print((args.output_dir / "manifest.json").resolve())


if __name__ == "__main__":
    edge_stability_cli()
