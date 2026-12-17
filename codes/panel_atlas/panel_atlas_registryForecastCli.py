import argparse
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import matplotlib as mpl
import pandas as pd

from .panel_registry_counts import panel_registry_counts
from .panel_registry_shifts import panel_registry_shifts
from .plot_registry_forecasts import plot_registry_forecasts
from .registry_double_shifts import registry_double_shifts
from .registry_forecast_table import registry_forecast_table
from .response_figure_style import FIGURE_STYLE
from .v1_release_files import FROZEN_INPUTS, v1_release_files


def registry_forecast_cli():
    """Repeat the fixed half-training comparison across all scorable Norman panel definitions."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache") / "cdse"
    parser = argparse.ArgumentParser(description="Check Norman panel-family sensitivity on development pairs.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--norman-dir", type=Path, default=cache / "GSE133344")
    parser.add_argument("--registry", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    results = args.root / "results"
    output = args.output_dir or results / "registry_forecasts"
    audit = json.loads((results / "panel_registry/registry-audit.json").read_text())
    training = json.loads((results / "parent_training/manifest.json").read_text())
    registry_path = args.registry or args.root / "data/csv/ALL_panels_validated.csv"
    sources = {
        registry_path: audit["source_sha256"]["ALL_panels_validated.csv"],
        results / "pair_split/pairs.csv": FROZEN_INPUTS["results/pair_split/pairs.csv"],
        results / "parent_training/predictions.csv": training["output_sha256"]["predictions.csv"],
        results / "panel_registry/norman-screen.csv": audit["output_sha256"]["norman-screen.csv"],
    }
    for path, expected in sources.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected input for the panel sensitivity analysis: {path}")
    registry = pd.read_csv(registry_path, keep_default_na=False)
    panels = registry.loc[registry.dataset.eq("norman")]
    pairs = pd.read_csv(results / "pair_split/pairs.csv").query("split == 'development'").copy()
    pairs = pairs.sort_values(["target_a", "target_b"])
    original = pd.read_csv(results / "parent_training/predictions.csv").sort_values(["target_a", "target_b"])
    screened = pd.read_csv(results / "panel_registry/norman-screen.csv").set_index("program")
    print("Measuring single responses and reconstructing the original cell splits.", flush=True)
    cells, counts, coverage = panel_registry_counts(args.root, args.norman_dir)
    targets, shifts = panel_registry_shifts(cells, counts, coverage.index)
    print("Measuring development doubles against D controls.", flush=True)
    doubles = registry_double_shifts(args.root, args.norman_dir, pairs, coverage.index)
    table, summary, difference = registry_forecast_table(panels, screened, original, pairs, targets, shifts, doubles)
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as scratch, mpl.rc_context(FIGURE_STYLE):
        stage = Path(scratch)
        table.to_csv(stage / "program-errors.csv", index=False, float_format="%.12g")
        summary.to_csv(stage / "family-errors.csv", index=False, float_format="%.12g")
        figure = plot_registry_forecasts(summary)
        figure.savefig(stage / "family-errors.png", dpi=400, metadata={"Software": "CDSE"})
        figure.savefig(stage / "family-errors.svg", metadata={"Creator": "CDSE", "Date": None})
        figure.clear()
        receipt = {
            "input_sha256": {path.name: digest for path, digest in sources.items()},
            "output_sha256": v1_release_files(stage), "programs": len(table), "development_pairs": len(pairs),
            "design": "Fixed ridge 0.1, measured development doubles, ten swapped single splits, original folds",
            "selection": "At least four eligible S-screened genes, ignoring all response-dependent quality flags",
            "maximum_primary_discrepancy": difference,
        }
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*receipt["output_sha256"], "manifest.json"]:
            (stage / name).replace(output / name)
    print((output / "manifest.json").resolve())


if __name__ == "__main__":
    registry_forecast_cli()
