"""Build ranked comparisons on common RNA outcomes and separate expanded-panel performance summaries."""

import argparse
from pathlib import Path

import pandas as pd

from .compare_leaders import compare_leaders
from .family_counts import family_counts
from .feature_reliability import feature_reliability
from .validate_anchors import validate_anchors
from .pair_errors import pair_errors
from .plot_family_forecasts import plot_family_forecasts
from .rank_metrics import rank_metrics
from .replay_core_ensemble import replay_core_ensemble


def review_families(root: Path, output: Path, evaluation: str):
    """Assemble one evaluation stage, verify inputs and write review tables with a paired-contrast figure."""
    source = root / "results"
    datasets = ["norman", "wessels"] if evaluation == "development" else ["norman"]
    counts = family_counts(pd.read_csv(source / "family_inputs/panel-eligibility.csv"))
    chunks = []
    for dataset in datasets:
        for task in ["common", "own"]:
            path = source / "family_models" / f"{dataset}-{evaluation}-{task}.csv.gz"
            data = pd.read_csv(path, float_precision="round_trip")
            if evaluation == "development" and task == "common":
                validate_anchors(root, data, dataset)
                if dataset == "wessels":
                    replay_core_ensemble(root, data)
            chunks.append(pair_errors(data, dataset, evaluation, task))
    paired = pd.concat(chunks, ignore_index=True)
    summary = rank_metrics(paired, counts)
    native = summary.loc[summary.task.eq("own")]
    if not native.panels_control_pass.eq(native.n_endpoints).all():
        raise ValueError("Own-panel forecasts should cover every control-qualified endpoint.")
    common = summary.loc[summary.task.eq("common")]
    core = ["dataset", "evaluation", "ensemble_rank", "family", "panels_supplied", "panels_control_pass",
            "control_pass_share", "panels_after_anchor_mask", "n_pairs", "n_endpoints", "addition_mae",
            "calibrated_sum_mae", "ridge_mae", "ensemble_mae", "ridge_gain_over_addition",
            "ensemble_gain_over_addition", "ridge_gain_over_anchor_only", "ensemble_gain_over_anchor_only"]
    output.mkdir(parents=True, exist_ok=True)
    common.loc[common.family.ne("anchor_only"), core].to_csv(output / f"{evaluation}-ranked-families.csv", index=False)
    summary.to_csv(output / f"{evaluation}-metrics.csv", index=False)
    native.dropna(axis="columns", how="all").to_csv(output / f"{evaluation}-own-panels.csv", index=False)
    compare_leaders(paired).to_csv(output / f"{evaluation}-lead-sensitivity.csv", index=False)
    paired.to_csv(output / f"{evaluation}-pair-errors.csv.gz", index=False, compression={"method":"gzip","mtime":0})
    if evaluation == "development":
        feature_reliability(root, datasets).to_csv(output / "development-input-reliability.csv", index=False)
    plot_family_forecasts(summary, output / "figures", evaluation)
    return common[core]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--evaluation", choices=["development", "historical"], default="development")
    opts = parser.parse_args()
    review_families(opts.root, opts.output_dir or opts.root / "results/family_review", opts.evaluation)
