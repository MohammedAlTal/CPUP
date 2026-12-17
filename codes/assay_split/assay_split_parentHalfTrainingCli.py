import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import pandas as pd

from .development_ridge_path import PENALTIES
from .fit_parent_half_training import fit_parent_half_training
from .fit_ridge_fold import RIDGE_PENALTY
from .parent_training_errors import parent_training_errors
from .parent_training_relationships import parent_training_relationships
from .plot_parent_half_training import plot_parent_half_training
from .response_figure_style import FIGURE_STYLE
from .ridge_development_rows import ridge_development_rows
from .v1_release_files import FROZEN_INPUTS, v1_release_files


TRAINING_FILES = ("development_addition/development-addition.csv", "pair_split/pairs.csv",
                  "development_addition/single-score-scales.csv", "single_responses/half-scores.csv")


def parent_half_training_cli():
    """Check the development inputs, refit all matched comparisons and publish the review files."""
    parser = argparse.ArgumentParser(description="Compare same-half and opposite-half training on 104 Norman pairs.")
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/parent_training"))
    args = parser.parse_args()
    hashes = {name: FROZEN_INPUTS["results/" + name] for name in TRAINING_FILES}
    tables = {}
    for name, expected in hashes.items():
        path = args.results_dir / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected input for the frozen development comparison: {path}")
        tables[path.name] = pd.read_csv(path)
    rows = ridge_development_rows(tables["development-addition.csv"], tables["pairs.csv"],
                                 tables["single-score-scales.csv"])
    output = fit_parent_half_training(rows, tables["half-scores.csv"])
    output.update(parent_training_errors(output["predictions"], output["parent-holdouts"]))
    output["relationships"] = parent_training_relationships(output["predictions"])
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as scratch, mpl.rc_context(FIGURE_STYLE):
        stage = Path(scratch)
        for name, table in output.items():
            table.to_csv(stage / f"{name}.csv", index=False, float_format="%.15g")
        figure = plot_parent_half_training(output["errors"], output["contrasts"])
        figure.savefig(stage / "parent-training.png", dpi=400, metadata={"Software": "CDSE"})
        figure.savefig(stage / "parent-training.svg", metadata={"Creator": "CDSE", "Date": None})
        figure.clear()
        manifest = {
            "input_sha256": hashes, "output_sha256": v1_release_files(stage),
            "rows": {name: len(frame) for name, frame in output.items()},
            "primary": "D-based observed doubles, 104 pairs, 4 signed programs, original 5 folds",
            "training": "20 equal rows per pair, seeds 4500–4509, A and B exchanged within each seed",
            "prediction": "Full parent sum plus correction evaluated at full parent features, in log2 units",
            "fixed_penalty": RIDGE_PENALTY, "secondary_grid": PENALTIES,
            "tuning": "Inner validation MAE over original remaining folds, shared across half arms, largest penalty on ties",
            "contrasts": "First minus second standardized MAE, negative favors first",
            "uncertainty": "10000 pair bootstrap draws, seed 4482, fixed predictions, shared parents",
            "parent_check": "Remove incident doubles for each parent, average losses within pair before summary",
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*manifest["output_sha256"], "manifest.json"]:
            (stage / name).replace(args.output_dir / name)
    print((args.output_dir / "manifest.json").resolve())


if __name__ == "__main__":
    parent_half_training_cli()
