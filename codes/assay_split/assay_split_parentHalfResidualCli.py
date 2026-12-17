import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import pandas as pd

from .audit_parent_half_residuals import audit_parent_half_residuals
from .plot_parent_half_residuals import plot_parent_half_residuals

SOURCE_HASHES = {
    "development_addition/development-labels.csv": "e8a986bb072a01fb7930b4f4243a5adb0e6e97cf254187e4bd846e1320e90eed",
    "development_addition/single-score-scales.csv": "823e492e381c47eddda2d02d354e1b8af409ed69fa35a4bba9d2a2406e417be1",
    "single_responses/half-scores.csv": "b82f029064572d155c1ca5e98da02921c8683a3d3d5992ce2281b1ce9d379fd6",
}


def parent_half_residual_cli() -> None:
    """Check frozen development inputs and export the parent-half residual comparisons."""
    parser = argparse.ArgumentParser(description="Audit shared parent measurement noise on the 104 development doubles.")
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/expansion_review"))
    args = parser.parse_args()
    tables = {}
    for name, expected in SOURCE_HASHES.items():
        source = args.results_dir / name
        if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected development input: {name}")
        tables[source.name] = pd.read_csv(source)
    output = audit_parent_half_residuals(tables["development-labels.csv"], tables["single-score-scales.csv"],
                                         tables["half-scores.csv"])
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as scratch, mpl.rc_context(
        {"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "cdse-parent-half-residuals"}
    ):
        stage = Path(scratch)
        hashes = {}
        for name, table in output.items():
            filename = f"parent-half-{name}.csv"
            table.to_csv(stage / filename, index=False, float_format="%.15g")
            hashes[filename] = hashlib.sha256((stage / filename).read_bytes()).hexdigest()
        figure = plot_parent_half_residuals(output["summary"])
        for ext, metadata in (("png", {"Software": "CDSE"}), ("svg", {"Creator": "CDSE", "Date": None})):
            filename = "parent-half-residuals." + ext
            figure.savefig(stage / filename, dpi=400, metadata=metadata)
            hashes[filename] = hashlib.sha256((stage / filename).read_bytes()).hexdigest()
        figure.clear()
        manifest = {
            "input_sha256": SOURCE_HASHES, "output_sha256": hashes,
            "rows": {key: len(table) for key, table in output.items()},
            "cohort": "104 frozen development doubles, 4 primary programs, 5 outer folds",
            "rotations": "10 balanced splits of parent and S-control cells, tested in both directions",
            "residual": "Measured D-based double shift minus the indicated parent-single sum, in log2 units",
            "correction": "Fit ridge on same-half residuals in other folds, then score each held-out pair once",
            "opposite_corrected_mae": "Diagnostic forecast adds the same correction to the opposite-half sum",
            "summary": "Median and range over 20 related rotations per program; the double outcome is shared",
        }
        receipt = "parent-half-audit.json"
        (stage / receipt).write_text(json.dumps(manifest, indent=2) + "\n")
        for filename in [*hashes, receipt]:
            (stage / filename).replace(args.output_dir / filename)
    print((args.output_dir / receipt).resolve())


if __name__ == "__main__":
    parent_half_residual_cli()
