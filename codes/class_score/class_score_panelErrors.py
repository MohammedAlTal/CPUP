"""Summarize held-out errors for each native program and common RNA endpoint."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def panel_errors(root, output_dir):
    """Average pair errors within each endpoint and compare each model with addition and calibrated sum."""
    methods = ["addition", "calibrated_sum", "ridge", "ordinary_ensemble", "ensemble"]
    records = []
    for screen in ("norman", "wessels"):
        for task in ("own", "common"):
            source = root / f"results/family_models/{screen}-development-{task}.csv.gz"
            keys = ["family", "panel_id"]
            columns = [*keys, "target_a", "target_b", "observed", "scale", *methods]
            data = pd.read_csv(source, usecols=columns)
            if data.duplicated([*keys, "target_a", "target_b"]).any() or data.scale.le(0).any():
                raise ValueError(f"Duplicate pair or invalid scale in {source.name}.")
            errors = data[methods].sub(data.observed, axis=0).abs()
            scaled = errors.div(data.scale, axis=0).join(data[keys])
            by_panel = scaled.groupby(keys, sort=True)
            summary = by_panel[methods].mean().add_suffix("_mae")
            summary["n_pairs"] = by_panel.size()
            summary["ensemble_mae_log2"] = errors.join(data[keys]).groupby(keys).ensemble.mean()
            summary["scale_log2"] = data.groupby(keys).scale.first()
            summary["ensemble_gain_over_addition"] = summary.addition_mae - summary.ensemble_mae
            summary["ridge_gain_over_addition"] = summary.addition_mae - summary.ridge_mae
            summary["ensemble_gain_over_calibrated_sum"] = summary.calibrated_sum_mae - summary.ensemble_mae
            if not np.isfinite(summary.to_numpy()).all():
                raise ValueError(f"Incomplete panel errors in {source.name}.")
            records.append(summary.reset_index().assign(dataset=screen, evaluation="development", task=task))
    output_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(records, ignore_index=True).to_csv(output_dir / "development-panel-errors.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path, default=Path("results/family_review"))
    args = parser.parse_args()
    panel_errors(args.root, args.output_dir)
